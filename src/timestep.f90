module timestep
    use makegrid
    use TwoD_SS
    implicit none

    contains

    ! Global explicit time step from the face-based spectral radius:
    !   dt = CFL * min over cells of  vol / sum over faces (|u.n| + c)*Sf
    ! (the previous version used min(vol) -- an AREA -- as a length scale,
    ! so the "CFL" input was not actually a CFL). Face loop, so this stays
    ! dimension-agnostic.
    subroutine compute_timestep(CFL, gamma, U, dt, ugrid, face, fconn)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: CFL, gamma, U(neq,ugrid%nc)
        real(8), intent(out)        :: dt
        real(8)                     :: r, velmag2, P
        real(8)                     :: uvel(ugrid%nc), vvel(ugrid%nc), c(ugrid%nc)
        real(8)                     :: lamsum(ugrid%nc), lam, lamL, lamR
        integer                     :: i, CL, CR

        do i = 1, ugrid%nc
            r = U(1,i)
            if (r <= 0.0d0) then
                print *, 'ERROR: nonpositive density in cell', i, 'rho=', r
                stop
            end if
            uvel(i) = U(2,i) / r
            vvel(i) = U(3,i) / r
            velmag2 = uvel(i)**2 + vvel(i)**2
            P = (gamma - 1.0d0) * (U(4,i) - 0.5d0 * r * velmag2)
            if (P <= 0.0d0) then
                print *, 'ERROR: nonpositive pressure in cell', i, 'P=', P
                stop
            end if
            c(i) = sqrt(gamma * P / r)
        end do

        lamsum(:) = 0.0d0
        do i = 1, ugrid%nf
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            lamL = abs(uvel(CL)*face%nx(i) + vvel(CL)*face%ny(i)) + c(CL)
            if (CR > 0) then
                lamR = abs(uvel(CR)*face%nx(i) + vvel(CR)*face%ny(i)) + c(CR)
                lam  = max(lamL, lamR)
                lamsum(CR) = lamsum(CR) + lam * face%Sf(i)
            else
                lam = lamL
            end if
            lamsum(CL) = lamsum(CL) + lam * face%Sf(i)
        end do

        dt = CFL * minval(ugrid%vol(:) / lamsum(:))
    end subroutine

    ! Returns Flux*Area
    subroutine update_solution(U, F, ugrid, face, fconn, deltaU)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(neq, ugrid%nc), F(neq, ugrid%nf)
        real(8), intent(out)        :: deltaU(neq, ugrid%nc)
        integer                     :: i, nc, nf, CL, CR            ! For Looping over faces

        nc = ugrid%nc
        nf = ugrid%nf
        
        deltaU(:,:) = 0.0d0

        do i = 1,nf
            CL = fconn%CL(i)
            !print *, 'For face i',i, 'CL is ', CL
            CR = fconn%CR(i)

            ! All faces have a left cell. Not all faces have a right cell.
            ! Every face normal points from CL toward CR (outward at
            ! boundaries), so F leaves CL and enters CR — no zone cases.
            deltaU(:,CL) = deltaU(:,CL) - F(:,i)
            if (CR .gt. 0) deltaU(:,CR) = deltaU(:,CR) + F(:,i)
        end do

            ! do i = 1, min(10, nc)
            !     print '(A,I4,A,4(1X,E12.4))','deltaU cell=', i, ' =', deltaU(1,i), deltaU(2,i), deltaU(3,i), deltaU(4,i)
            ! end do
    end subroutine

    subroutine implicit_timestep(ugrid, face, fconn, cconn, U, Ug, M, dt, Ap, Am, deltaU, RHS, gamma, E_mat)
        implicit none

        ! ---- arguments ----
        type(UGridType), intent(in) :: ugrid
        type(FaceType),  intent(in) :: face
        type(FaceConn),  intent(in) :: fconn
        type(CellConn),  intent(in) :: cconn
        real(8), intent(inout)      :: U(neq, ugrid%nc), Ug(neq, ugrid%nf)
        real(8), intent(inout)      :: RHS(neq, ugrid%nc)
        real(8), intent(in)         :: M, dt, E_mat(neq,neq, ugrid%nf)
        real(8), intent(inout)      :: Ap(neq,neq, ugrid%nf), Am(neq,neq, ugrid%nf)
        real(8), intent(out)        :: deltaU(neq, ugrid%nc)
        real(8), intent(in)         :: gamma

        ! ---- locals ----
        integer :: i, nc, nf, info
        integer :: k, kmax
        integer :: fL, fR, fT, fB
        integer :: CL, CR, CB, CT
        real(8), allocatable :: dU_old(:,:), dU_new(:,:), F_imp(:,:)
        real(8), allocatable :: C_matrix(:,:,:), Cinv(:,:,:)
        real(8) :: off_diagonal_terms(neq)

        nc = ugrid%nc
        nf = ugrid%nf

        ! allocate working arrays
        allocate(dU_old(neq, nc), dU_new(neq, nc), F_imp(neq, nf))

        ! If your build_coefficient_matrices expects an allocated target, allocate here.
        ! If build_coefficient_matrices itself allocates C_matrix, remove or comment out the allocate below.
        if (.not. allocated(C_matrix)) allocate(C_matrix(neq,neq,nc))
        allocate(Cinv(neq,neq,nc))

        ! initialize
        dU_old = 0.0d0
        dU_new = 0.0d0
        F_imp   = 0.0d0
        C_matrix = 0.0d0
        Cinv     = 0.0d0

        kmax = 3

        ! build coefficient matrices (this routine should fill C_matrix(:,:,i))
        call build_coefficient_matrices(ugrid, face, cconn, Ap, dt, C_matrix)
        ! If build_coefficient_matrices returns inverses already in C_matrix then good.
        ! If it returns raw diagonal blocks, you may need to invert them here (use small 4x4 solver).

        do k = 1, kmax

            ! perform one relaxation sweep (block Jacobi-like update using dU_old)
            do i = 1, nc
                fL = cconn%faceL(i)
                fR = cconn%faceR(i)
                fB = cconn%faceB(i)
                fT = cconn%faceT(i)

                CL = cconn%CL(i)
                CR = cconn%CR(i)
                CB = cconn%CB(i)
                CT = cconn%CT(i)

                ! zero the off-diagonal contribution
                off_diagonal_terms = 0.0d0

                ! Add neighbor contributions safely: check that face and neighbor indices are > 0
                if (fR > 0 .and. CR > 0 .and. face%ftype(fR) .eq. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fR) * matmul( Am(:,:,fR), dU_old(:,CR) )
                elseif (fR > 0 .and. CR > 0 .and. face%ftype(fR) .ne. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fR) * matmul(Am(:,:,fR), matmul(E_mat(:,:,fR), dU_old(:,i)))
                end if
            
                if (fL > 0 .and. CL > 0 .and. face%ftype(fL) .eq. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fL) * matmul( Am(:,:,fL), dU_old(:,CL) )
                elseif (fL > 0 .and. CL > 0 .and. face%ftype(fL) .ne. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fL) * matmul(Am(:,:,fL), matmul(E_mat(:,:,fL), dU_old(:,i)))
                end if

                if (fT > 0 .and. CT > 0 .and. face%ftype(fT) .eq. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fT) * matmul( Am(:,:,fT), dU_old(:,CT) )
                elseif (fT > 0 .and. CT > 0 .and. face%ftype(fT) .ne. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fT) * matmul(Am(:,:,fT), matmul(E_mat(:,:,fT), dU_old(:,i)))
                end if

                if (fB > 0 .and. CB > 0 .and. face%ftype(fB) .eq. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fB) * matmul( Am(:,:,fB), dU_old(:,CB) )
                elseif (fB > 0 .and. CB > 0 .and. face%ftype(fB) .ne. 0) then
                    off_diagonal_terms = off_diagonal_terms + face%Sf(fB) * matmul(Am(:,:,fB), matmul(E_mat(:,:,fB), dU_old(:,i)))
                end if

                ! Apply coefficient matrix for this cell: C_matrix(:,:,i) must be 4x4
                call invert4x4_algebraic( C_matrix(:,:,i), Cinv(:,:,i), info )
                ! Note: ensure build_coefficient_matrices produced C_matrix(:,:,i) suitable for immediate matmul
                dU_new(:,i) = matmul( Cinv(:,:,i), (RHS(:,i) + off_diagonal_terms) )

            end do

            ! update iteration state
            dU_old = dU_new

        end do

        ! final result
        deltaU = dU_new

        ! deallocate local temporaries (optional)
        if (allocated(dU_old)) deallocate(dU_old)
        if (allocated(dU_new)) deallocate(dU_new)
        if (allocated(F_imp))  deallocate(F_imp)
        ! do NOT deallocate C_matrix here if you expect it to persist back to caller;
        ! only deallocate if you allocated it locally and do not need it after this subroutine.

    end subroutine implicit_timestep


    subroutine build_coefficient_matrices(ugrid, face, cconn, Ap, dt, C_matrix)
        ! Build diagonal coefficient matrix C for each cell
        ! C = (V/dt)*I + sum of A+ contributions from all faces
        use makegrid
        implicit none
        
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(CellConn), intent(in)  :: cconn
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nf), dt
        real(8), intent(out)        :: C_matrix(neq,neq,ugrid%nc)

        integer :: j, k, fL, fR, fT, fB
        real(8) :: vol, identity(neq,neq), Sf_val
        
        ! E_mat(4,4,ugrid%nf) is indexed from nif+1 to nf

        ! Identity matrix
        identity = 0.0d0
        do k = 1, neq
            identity(k,k) = 1.0d0
        end do
        
        ! Loop over all cells
        do j = 1, ugrid%nc
            vol = ugrid%vol(j)
            
            ! Start with time-stepping term: (V/dt)*I
            C_matrix(:,:,j) = (vol / dt) * identity
            
            ! Add A+ contributions from all faces
            fL = cconn%faceL(j)
            fR = cconn%faceR(j)
            fB = cconn%faceB(j)
            fT = cconn%faceT(j)
            
            Sf_val = face%Sf(fL)            
            C_matrix(:,:,j) = C_matrix(:,:,j) + Ap(:,:,fL) * Sf_val
            
            Sf_val = face%Sf(fR)
            C_matrix(:,:,j) = C_matrix(:,:,j) + Ap(:,:,fR) * Sf_val
            
            Sf_val = face%Sf(fB)
            C_matrix(:,:,j) = C_matrix(:,:,j) + Ap(:,:,fB) * Sf_val
            
            Sf_val = face%Sf(fT)
            C_matrix(:,:,j) = C_matrix(:,:,j) + Ap(:,:,fT) * Sf_val
            
        end do
        
    end subroutine build_coefficient_matrices

    subroutine invert4x4_algebraic(A, Ainv, info)
        implicit none
        real(8), intent(in)  :: A(4,4)
        real(8), intent(out) :: Ainv(4,4)
        integer, intent(out) :: info
        real(8) :: det
        real(8) :: m11,m12,m13,m14,m21,m22,m23,m24
        real(8) :: m31,m32,m33,m34,m41,m42,m43,m44

        info = 0

        ! assign elements for convenience
        m11 = A(1,1); m12 = A(1,2); m13 = A(1,3); m14 = A(1,4)
        m21 = A(2,1); m22 = A(2,2); m23 = A(2,3); m24 = A(2,4)
        m31 = A(3,1); m32 = A(3,2); m33 = A(3,3); m34 = A(3,4)
        m41 = A(4,1); m42 = A(4,2); m43 = A(4,3); m44 = A(4,4)

        ! compute determinant
        det = m11*m22*m33*m44 + m11*m23*m34*m42 + m11*m24*m32*m43 &
            + m12*m21*m34*m43 + m12*m23*m31*m44 + m12*m24*m33*m41 &
            + m13*m21*m32*m44 + m13*m22*m34*m41 + m13*m24*m31*m42 &
            + m14*m21*m33*m42 + m14*m22*m31*m43 + m14*m23*m32*m41 &
            - m11*m22*m34*m43 - m11*m23*m32*m44 - m11*m24*m33*m42 &
            - m12*m21*m33*m44 - m12*m23*m34*m41 - m12*m24*m31*m43 &
            - m13*m21*m34*m42 - m13*m22*m31*m44 - m13*m24*m32*m41 &
            - m14*m21*m32*m43 - m14*m22*m33*m41 - m14*m23*m31*m42

        if (abs(det) < 1.0d-18) then
            info = 1
            return
        end if

        ! Compute inverse using cofactor/adjugate formula
        ! Each element is cofactor divided by determinant
        Ainv(1,1) =  ( m22*(m33*m44 - m34*m43) - m23*(m32*m44 - m34*m42) + m24*(m32*m43 - m33*m42) ) / det
        Ainv(1,2) = -( m12*(m33*m44 - m34*m43) - m13*(m32*m44 - m34*m42) + m14*(m32*m43 - m33*m42) ) / det
        Ainv(1,3) =  ( m12*(m23*m44 - m24*m43) - m13*(m22*m44 - m24*m42) + m14*(m22*m43 - m23*m42) ) / det
        Ainv(1,4) = -( m12*(m23*m34 - m24*m33) - m13*(m22*m34 - m24*m32) + m14*(m22*m33 - m23*m32) ) / det

        Ainv(2,1) = -( m21*(m33*m44 - m34*m43) - m23*(m31*m44 - m34*m41) + m24*(m31*m43 - m33*m41) ) / det
        Ainv(2,2) =  ( m11*(m33*m44 - m34*m43) - m13*(m31*m44 - m34*m41) + m14*(m31*m43 - m33*m41) ) / det
        Ainv(2,3) = -( m11*(m23*m44 - m24*m43) - m13*(m21*m44 - m24*m41) + m14*(m21*m43 - m23*m41) ) / det
        Ainv(2,4) =  ( m11*(m23*m34 - m24*m33) - m13*(m21*m34 - m24*m31) + m14*(m21*m33 - m23*m31) ) / det

        Ainv(3,1) =  ( m21*(m32*m44 - m34*m42) - m22*(m31*m44 - m34*m41) + m24*(m31*m42 - m32*m41) ) / det
        Ainv(3,2) = -( m11*(m32*m44 - m34*m42) - m12*(m31*m44 - m34*m41) + m14*(m31*m42 - m32*m41) ) / det
        Ainv(3,3) =  ( m11*(m22*m44 - m24*m42) - m12*(m21*m44 - m24*m41) + m14*(m21*m42 - m22*m41) ) / det
        Ainv(3,4) = -( m11*(m22*m34 - m24*m32) - m12*(m21*m34 - m24*m31) + m14*(m21*m32 - m22*m31) ) / det

        Ainv(4,1) = -( m21*(m32*m43 - m33*m42) - m22*(m31*m43 - m33*m41) + m23*(m31*m42 - m32*m41) ) / det
        Ainv(4,2) =  ( m11*(m32*m43 - m33*m42) - m12*(m31*m43 - m33*m41) + m13*(m31*m42 - m32*m41) ) / det
        Ainv(4,3) = -( m11*(m22*m43 - m23*m42) - m12*(m21*m43 - m23*m41) + m13*(m21*m42 - m22*m41) ) / det
        Ainv(4,4) =  ( m11*(m22*m33 - m23*m32) - m12*(m21*m33 - m23*m31) + m13*(m21*m32 - m22*m31) ) / det

    end subroutine invert4x4_algebraic



end module