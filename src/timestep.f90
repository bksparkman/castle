module timestep
    use makegrid
    use TwoD_SS
    use visc_fluxes
    implicit none

    contains

    ! Global explicit time step from the face-based spectral radius:
    !   dt = CFL * min over cells of  vol / sum over faces (|u.n| + c)*Sf
    ! (the previous version used min(vol) -- an AREA -- as a length scale,
    ! so the "CFL" input was not actually a CFL). Face loop, so this stays
    ! dimension-agnostic.
    ! Viscous runs (ivisc > 0) add the diffusive spectral radius per
    ! face,  2 * nu_hat * Sf^2 / vol  with
    ! nu_hat = max(4/3, gamma/Pr) * mu / rho, so viscosity-dominated
    ! cases (e.g. Taylor-Green validation) stay inside the explicit
    ! diffusion limit with the same CFL input.
    subroutine compute_timestep(CFL, gamma, U, dt, ugrid, face, fconn, &
                                ivisc, visc_law, mu0, Pr)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: CFL, gamma, U(neq,ugrid%nc)
        integer, intent(in)         :: ivisc, visc_law
        real(8), intent(in)         :: mu0, Pr
        real(8), intent(out)        :: dt
        real(8)                     :: r, velmag2, P, T, cvfac
        real(8)                     :: uvel(ugrid%nc), vvel(ugrid%nc), c(ugrid%nc)
        real(8)                     :: nuhat(ugrid%nc)
        real(8)                     :: lamsum(ugrid%nc), lam, lamL, lamR
        integer                     :: i, CL, CR

        cvfac = max(4.0d0/3.0d0, gamma/Pr)
        nuhat(:) = 0.0d0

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
            if (ivisc > 0) then
                T = P / (r * Rgas)
                nuhat(i) = cvfac * viscosity(T, visc_law, mu0) / r
            end if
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

            if (ivisc > 0) then
                lamsum(CL) = lamsum(CL) + 2.0d0*nuhat(CL) * face%Sf(i)**2 / ugrid%vol(CL)
                if (CR > 0) &
                    lamsum(CR) = lamsum(CR) + 2.0d0*nuhat(CR) * face%Sf(i)**2 / ugrid%vol(CR)
            end if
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

    !================================================================
    ! Implicit time integration (inviscid), rebuilt from
    !   Wright, Candler & Bose, AIAA J. 36(9) 1998 (DPLR paper), and
    !   Candler, Subbareddy & Nompelis, hypersonic-CFD chapter, Sec. IV.
    !
    ! Starting equation (chapter Eq. 51, no source term, times V):
    !
    !   (V/dt) dU_c + sum_{faces f of c} s_cf * Sf * (A+_f dU_CL + A-_f dU_CR)
    !       = res_c
    !
    ! where s_cf = +1 if c = CL(f), -1 if c = CR(f) (every face normal
    ! points CL -> CR), res_c is the accumulated explicit flux residual
    ! from update_solution (so U^explicit = U + dt/V * res), and A+/A-
    ! are the MSW1 split-flux Jacobians already computed per face.
    !
    ! Per-cell diagonal block (paper Eq. 1 grouped by cell):
    !   D_c = (V/dt) I + sum_{c=CL} Sf A+_f - sum_{c=CR} Sf A-_f
    ! Boundary faces (c is always CL there): the ghost update is tied
    ! to the interior cell, dU_ghost = E_f dU_c, so the whole face folds
    ! into the diagonal:  D_c += Sf (A+_f + A-_f E_f).
    ! Off-diagonal coupling through interior face f:
    !   row CL, neighbor CR:  + Sf A-_f
    !   row CR, neighbor CL:  - Sf A+_f
    !================================================================

    ! D_c for every cell, assembled with a face loop (dimension-agnostic).
    subroutine build_implicit_diag(ugrid, face, fconn, Ap, Am, E_mat, dt, D)
        type(UGridType), intent(in) :: ugrid
        type(FaceType),  intent(in) :: face
        type(FaceConn),  intent(in) :: fconn
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nf), dt
        real(8), intent(out)        :: D(neq,neq,ugrid%nc)
        integer :: c, f, k, CL, CR
        real(8) :: Sfv

        D(:,:,:) = 0.0d0
        do c = 1, ugrid%nc
            do k = 1, neq
                D(k,k,c) = ugrid%vol(c) / dt
            end do
        end do

        do f = 1, ugrid%nf
            CL  = fconn%CL(f)
            CR  = fconn%CR(f)
            Sfv = face%Sf(f)
            if (face%ftype(f) == 0) then
                D(:,:,CL) = D(:,:,CL) + Sfv * Ap(:,:,f)
                D(:,:,CR) = D(:,:,CR) - Sfv * Am(:,:,f)
            else
                D(:,:,CL) = D(:,:,CL) + Sfv * (Ap(:,:,f) + matmul(Am(:,:,f), E_mat(:,:,f)))
            end if
        end do
    end subroutine build_implicit_diag

    !----------------------------------------------------------------
    ! Full-matrix DP-LUR point relaxation (paper Eq. 2, with the exact
    ! split Jacobians on the diagonal instead of the Yoon-Jameson
    ! spectral-radius approximation, since Ap/Am are already stored):
    !   dU(0) = D^-1 res
    !   dU(k) = D^-1 (res - Offdiag * dU(k-1)),  k = 1..kmax
    ! Pure face loops: no structured indices needed.
    !----------------------------------------------------------------
    subroutine dplur_point(ugrid, face, fconn, Ap, Am, E_mat, dt, kmax, res, deltaU)
        type(UGridType), intent(in) :: ugrid
        type(FaceType),  intent(in) :: face
        type(FaceConn),  intent(in) :: fconn
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nf), dt
        integer, intent(in)         :: kmax
        real(8), intent(in)         :: res(neq, ugrid%nc)
        real(8), intent(out)        :: deltaU(neq, ugrid%nc)

        real(8), allocatable :: D(:,:,:), Dinv(:,:,:), dU_old(:,:), rhs(:,:)
        integer :: c, f, k, CL, CR, ok
        real(8) :: Sfv

        allocate(D(neq,neq,ugrid%nc), Dinv(neq,neq,ugrid%nc))
        allocate(dU_old(neq,ugrid%nc), rhs(neq,ugrid%nc))

        call build_implicit_diag(ugrid, face, fconn, Ap, Am, E_mat, dt, D)
        do c = 1, ugrid%nc
            call invert_block(D(:,:,c), Dinv(:,:,c), ok)
            if (ok /= 0) then
                print *, 'ERROR: singular implicit diagonal block, cell', c
                stop 1
            end if
        end do

        ! k = 0: ignore all off-diagonal coupling
        do c = 1, ugrid%nc
            deltaU(:,c) = matmul(Dinv(:,:,c), res(:,c))
        end do

        do k = 1, kmax
            dU_old(:,:) = deltaU(:,:)
            rhs(:,:) = res(:,:)
            do f = 1, ugrid%nf
                if (face%ftype(f) /= 0) cycle     ! boundary faces are folded into D
                CL  = fconn%CL(f)
                CR  = fconn%CR(f)
                Sfv = face%Sf(f)
                rhs(:,CL) = rhs(:,CL) - Sfv * matmul(Am(:,:,f), dU_old(:,CR))
                rhs(:,CR) = rhs(:,CR) + Sfv * matmul(Ap(:,:,f), dU_old(:,CL))
            end do
            do c = 1, ugrid%nc
                deltaU(:,c) = matmul(Dinv(:,:,c), rhs(:,c))
            end do
        end do

        deallocate(D, Dinv, dU_old, rhs)
    end subroutine dplur_point

    !----------------------------------------------------------------
    ! DPLR line relaxation (paper Eq. 3-4 / chapter Eq. 52).
    ! The j-direction (body-normal: wall is the j=1 boundary on the
    ! ramp, cylinder and plate grids) couplings stay on the left-hand
    ! side, giving one block-tridiagonal system per i-line; the
    ! i-direction couplings are lagged by one relaxation step:
    !   k = 0:      T dU(0) = res                     (no i-coupling)
    !   k = 1..kmax: T dU(k) = res - Offdiag_i dU(k-1)
    ! Lines come from each cell's stored logical (ic,jc) index -- no
    ! unstructured neighbor search.
    !----------------------------------------------------------------
    subroutine dplr_lines(ugrid, face, fconn, cconn, Ap, Am, E_mat, dt, kmax, res, deltaU)
        type(UGridType), intent(in) :: ugrid
        type(FaceType),  intent(in) :: face
        type(FaceConn),  intent(in) :: fconn
        type(CellConn),  intent(in) :: cconn
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nf), dt
        integer, intent(in)         :: kmax
        real(8), intent(in)         :: res(neq, ugrid%nc)
        real(8), intent(out)        :: deltaU(neq, ugrid%nc)

        real(8), allocatable :: D(:,:,:), suba(:,:,:), supa(:,:,:)
        real(8), allocatable :: rhs(:,:), dU_old(:,:)
        real(8), allocatable :: al(:,:,:), bl(:,:,:), cl(:,:,:), rl(:,:), xl(:,:)
        integer, allocatable :: cell_at(:,:)
        integer :: nlin, npt, c, f, k, il, j, nbr
        real(8) :: Sfv

        nlin = maxval(ugrid%ic)
        npt  = maxval(ugrid%jc)

        ! Map logical (j, i) -> unstructured cell index
        allocate(cell_at(npt, nlin))
        cell_at(:,:) = -1
        do c = 1, ugrid%nc
            cell_at(ugrid%jc(c), ugrid%ic(c)) = c
        end do
        if (any(cell_at < 0)) then
            print *, 'ERROR: dplr_lines needs a full logical (i,j) cell block'
            stop 1
        end if

        allocate(D(neq,neq,ugrid%nc), suba(neq,neq,ugrid%nc), supa(neq,neq,ugrid%nc))
        allocate(rhs(neq,ugrid%nc), dU_old(neq,ugrid%nc))
        allocate(al(neq,neq,npt), bl(neq,neq,npt), cl(neq,neq,npt), rl(neq,npt), xl(neq,npt))

        call build_implicit_diag(ugrid, face, fconn, Ap, Am, E_mat, dt, D)

        ! Per-cell sub/super-diagonal blocks (coupling to the j-1 / j+1
        ! cell of the same line) through the bottom/top faces. Boundary
        ! j-faces are already folded into D. The generic CL/CR test keeps
        ! this independent of any assumed face orientation.
        suba(:,:,:) = 0.0d0
        supa(:,:,:) = 0.0d0
        do c = 1, ugrid%nc
            f = cconn%faceB(c)
            if (face%ftype(f) == 0) then
                call offdiag_block(face, fconn, Ap, Am, f, c, suba(:,:,c), nbr)
                if (nbr /= cell_at(ugrid%jc(c)-1, ugrid%ic(c))) then
                    print *, 'ERROR: line construction mismatch (bottom), cell', c
                    stop 1
                end if
            end if
            f = cconn%faceT(c)
            if (face%ftype(f) == 0) then
                call offdiag_block(face, fconn, Ap, Am, f, c, supa(:,:,c), nbr)
                if (nbr /= cell_at(ugrid%jc(c)+1, ugrid%ic(c))) then
                    print *, 'ERROR: line construction mismatch (top), cell', c
                    stop 1
                end if
            end if
        end do

        dU_old(:,:) = 0.0d0
        deltaU(:,:) = 0.0d0

        do k = 0, kmax
            ! Right-hand side: residual plus lagged i-direction coupling
            rhs(:,:) = res(:,:)
            if (k > 0) then
                do c = 1, ugrid%nc
                    f = cconn%faceL(c)
                    if (face%ftype(f) == 0) call subtract_lagged(face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                    f = cconn%faceR(c)
                    if (face%ftype(f) == 0) call subtract_lagged(face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                end do
            end if

            ! One block-tridiagonal solve per line (independent lines:
            ! this is the data-parallel property)
            do il = 1, nlin
                do j = 1, npt
                    c = cell_at(j, il)
                    al(:,:,j) = suba(:,:,c)
                    bl(:,:,j) = D(:,:,c)
                    cl(:,:,j) = supa(:,:,c)
                    rl(:,j)   = rhs(:,c)
                end do
                call block_tridiag(npt, al, bl, cl, rl, xl)
                do j = 1, npt
                    deltaU(:, cell_at(j, il)) = xl(:,j)
                end do
            end do

            dU_old(:,:) = deltaU(:,:)
        end do

        deallocate(D, suba, supa, rhs, dU_old, al, bl, cl, rl, xl, cell_at)
    end subroutine dplr_lines

    ! Off-diagonal block of row c through interior face f, and the
    ! neighbor cell it multiplies:
    !   c = CL: block = +Sf A-_f, neighbor = CR
    !   c = CR: block = -Sf A+_f, neighbor = CL
    subroutine offdiag_block(face, fconn, Ap, Am, f, c, blk, nbr)
        type(FaceType), intent(in) :: face
        type(FaceConn), intent(in) :: fconn
        real(8), intent(in)        :: Ap(:,:,:), Am(:,:,:)
        integer, intent(in)        :: f, c
        real(8), intent(out)       :: blk(neq,neq)
        integer, intent(out)       :: nbr

        if (fconn%CL(f) == c) then
            blk = face%Sf(f) * Am(:,:,f)
            nbr = fconn%CR(f)
        else
            blk = -face%Sf(f) * Ap(:,:,f)
            nbr = fconn%CL(f)
        end if
    end subroutine offdiag_block

    ! rhs_c -= (off-diagonal block through f) * dU_old(neighbor)
    subroutine subtract_lagged(face, fconn, Ap, Am, f, c, dU_old, rhs_c)
        type(FaceType), intent(in) :: face
        type(FaceConn), intent(in) :: fconn
        real(8), intent(in)        :: Ap(:,:,:), Am(:,:,:), dU_old(:,:)
        integer, intent(in)        :: f, c
        real(8), intent(inout)     :: rhs_c(neq)

        if (fconn%CL(f) == c) then
            rhs_c = rhs_c - face%Sf(f) * matmul(Am(:,:,f), dU_old(:, fconn%CR(f)))
        else
            rhs_c = rhs_c + face%Sf(f) * matmul(Ap(:,:,f), dU_old(:, fconn%CL(f)))
        end if
    end subroutine subtract_lagged

    ! Block Thomas algorithm for  a_j x_{j-1} + b_j x_j + c_j x_{j+1} = r_j
    ! (a_1 and c_n are ignored/zero). Blocks are neq x neq.
    subroutine block_tridiag(n, a, b, c, r, x)
        integer, intent(in)  :: n
        real(8), intent(in)  :: a(neq,neq,n), b(neq,neq,n), c(neq,neq,n), r(neq,n)
        real(8), intent(out) :: x(neq,n)
        real(8) :: gam(neq,neq), ctil(neq,neq,n), dtil(neq,n), tmp(neq,neq)
        integer :: j, ok

        call invert_block(b(:,:,1), gam, ok)
        if (ok /= 0) then
            print *, 'ERROR: singular pivot block in line solve, j=1'
            stop 1
        end if
        ctil(:,:,1) = matmul(gam, c(:,:,1))
        dtil(:,1)   = matmul(gam, r(:,1))

        do j = 2, n
            tmp = b(:,:,j) - matmul(a(:,:,j), ctil(:,:,j-1))
            call invert_block(tmp, gam, ok)
            if (ok /= 0) then
                print *, 'ERROR: singular pivot block in line solve, j=', j
                stop 1
            end if
            ctil(:,:,j) = matmul(gam, c(:,:,j))
            dtil(:,j)   = matmul(gam, r(:,j) - matmul(a(:,:,j), dtil(:,j-1)))
        end do

        x(:,n) = dtil(:,n)
        do j = n-1, 1, -1
            x(:,j) = dtil(:,j) - matmul(ctil(:,:,j), x(:,j+1))
        end do
    end subroutine block_tridiag

    ! Invert a neq x neq block by Gauss-Jordan elimination with partial
    ! pivoting (works for any neq, unlike a hardcoded 4x4 adjugate).
    subroutine invert_block(A, Ainv, info)
        real(8), intent(in)  :: A(neq,neq)
        real(8), intent(out) :: Ainv(neq,neq)
        integer, intent(out) :: info
        real(8) :: w(neq, 2*neq), rowtmp(2*neq), piv
        integer :: i, j, p

        info = 0
        w(:, 1:neq) = A
        w(:, neq+1:2*neq) = 0.0d0
        do i = 1, neq
            w(i, neq+i) = 1.0d0
        end do

        do i = 1, neq
            p = i - 1 + maxloc(abs(w(i:neq, i)), 1)
            if (abs(w(p,i)) < 1.0d-30) then
                info = 1
                return
            end if
            if (p /= i) then
                rowtmp = w(i,:);  w(i,:) = w(p,:);  w(p,:) = rowtmp
            end if
            piv = w(i,i)
            w(i,:) = w(i,:) / piv
            do j = 1, neq
                if (j /= i) w(j,:) = w(j,:) - w(j,i) * w(i,:)
            end do
        end do

        Ainv = w(:, neq+1:2*neq)
    end subroutine invert_block

end module