module timestep
    ! Explicit time stepping and the topology-agnostic implicit building
    ! blocks (diagonal assembly, point relaxation, block-tridiagonal
    ! solve). DPLR LINE relaxation (dplr_lines), which needs the
    ! structured cell_conn_t/logical (ic,jc,kc) index, is split out to
    ! timestep_lines.f90 (Phase 4) since it has no unstructured
    ! equivalent and stays with grid_io.f90/SPINS.
    use mesh_types
    use flux_viscous
    use flux_inviscid_3d, only: ne3d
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
    subroutine compute_timestep(CFL, gamma, BigU, dt, ugrid, face, fconn, &
                                ivisc, visc_law, mu0, Pr)
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(in)         :: CFL, gamma, BigU(ne,ugrid%nel)
        integer, intent(in)         :: ivisc, visc_law
        real(8), intent(in)         :: mu0, Pr
        real(8), intent(out)        :: dt
        real(8)                     :: r, velmag2, p, T, cvfac
        real(8)                     :: u(ugrid%nel), v(ugrid%nel), c(ugrid%nel)
        real(8)                     :: nuhat(ugrid%nel)
        real(8)                     :: lamsum(ugrid%nel), lam, lamL, lamR
        integer                     :: i, CL, CR

        cvfac = max(4.0d0/3.0d0, gamma/Pr)
        nuhat(:) = 0.0d0

        do i = 1, ugrid%nel
            r = BigU(1,i)
            if (r <= 0.0d0) then
                print *, 'ERROR: nonpositive density in cell', i, 'rho=', r
                stop
            end if
            u(i) = BigU(2,i) / r
            v(i) = BigU(3,i) / r
            velmag2 = u(i)**2 + v(i)**2
            p = (gamma - 1.0d0) * (BigU(4,i) - 0.5d0 * r * velmag2)
            if (p <= 0.0d0) then
                print *, 'ERROR: nonpositive pressure in cell', i, 'p=', p
                stop
            end if
            c(i) = sqrt(gamma * p / r)
            if (ivisc > 0) then
                T = p / (r * Rgas)
                nuhat(i) = cvfac * viscosity(T, visc_law, mu0) / r
            end if
        end do

        lamsum(:) = 0.0d0
        do i = 1, ugrid%nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            lamL = abs(u(CL)*face%nx(i) + v(CL)*face%ny(i)) + c(CL)
            if (CR > 0) then
                lamR = abs(u(CR)*face%nx(i) + v(CR)*face%ny(i)) + c(CR)
                lam  = max(lamL, lamR)
                lamsum(CR) = lamsum(CR) + lam * face%ss(i)
            else
                lam = lamL
            end if
            lamsum(CL) = lamsum(CL) + lam * face%ss(i)

            if (ivisc > 0) then
                lamsum(CL) = lamsum(CL) + 2.0d0*nuhat(CL) * face%ss(i)**2 / ugrid%vol(CL)
                if (CR > 0) &
                    lamsum(CR) = lamsum(CR) + 2.0d0*nuhat(CR) * face%ss(i)**2 / ugrid%vol(CR)
            end if
        end do

        dt = CFL * minval(ugrid%vol(:) / lamsum(:))
    end subroutine

    ! 3D counterpart of compute_timestep above -- same face-based spectral
    ! radius, extended with w and nz (the 2D routine above only ever sees
    ! u,v,nx,ny, so it would silently under-estimate the spectral radius,
    ! and could pick an unstable dt, for any case with real wall-normal-k
    ! velocity, e.g. the 3D Taylor-Green vortex once vortex stretching
    ! spins up w).
    subroutine compute_timestep3d(CFL, gamma, BigU, dt, ugrid, face, fconn, &
                                  ivisc, visc_law, mu0, Pr)
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(in)         :: CFL, gamma, BigU(ne3d,ugrid%nel)
        integer, intent(in)         :: ivisc, visc_law
        real(8), intent(in)         :: mu0, Pr
        real(8), intent(out)        :: dt
        real(8)                     :: r, velmag2, p, T, cvfac
        real(8)                     :: u(ugrid%nel), v(ugrid%nel), w(ugrid%nel), c(ugrid%nel)
        real(8)                     :: nuhat(ugrid%nel)
        real(8)                     :: lamsum(ugrid%nel), lam, lamL, lamR
        integer                     :: i, CL, CR

        cvfac = max(4.0d0/3.0d0, gamma/Pr)
        nuhat(:) = 0.0d0

        do i = 1, ugrid%nel
            r = BigU(1,i)
            if (r <= 0.0d0) then
                print *, 'ERROR: nonpositive density in cell', i, 'rho=', r
                stop
            end if
            u(i) = BigU(2,i) / r
            v(i) = BigU(3,i) / r
            w(i) = BigU(4,i) / r
            velmag2 = u(i)**2 + v(i)**2 + w(i)**2
            p = (gamma - 1.0d0) * (BigU(5,i) - 0.5d0 * r * velmag2)
            if (p <= 0.0d0) then
                print *, 'ERROR: nonpositive pressure in cell', i, 'p=', p
                stop
            end if
            c(i) = sqrt(gamma * p / r)
            if (ivisc > 0) then
                T = p / (r * Rgas)
                nuhat(i) = cvfac * viscosity(T, visc_law, mu0) / r
            end if
        end do

        lamsum(:) = 0.0d0
        do i = 1, ugrid%nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            lamL = abs(u(CL)*face%nx(i) + v(CL)*face%ny(i) + w(CL)*face%nz(i)) + c(CL)
            if (CR > 0) then
                lamR = abs(u(CR)*face%nx(i) + v(CR)*face%ny(i) + w(CR)*face%nz(i)) + c(CR)
                lam  = max(lamL, lamR)
                lamsum(CR) = lamsum(CR) + lam * face%ss(i)
            else
                lam = lamL
            end if
            lamsum(CL) = lamsum(CL) + lam * face%ss(i)

            if (ivisc > 0) then
                lamsum(CL) = lamsum(CL) + 2.0d0*nuhat(CL) * face%ss(i)**2 / ugrid%vol(CL)
                if (CR > 0) &
                    lamsum(CR) = lamsum(CR) + 2.0d0*nuhat(CR) * face%ss(i)**2 / ugrid%vol(CR)
            end if
        end do

        dt = CFL * minval(ugrid%vol(:) / lamsum(:))
    end subroutine compute_timestep3d

    ! Returns Flux*Area. Assumed-shape state arrays: dimension-agnostic in
    ! the equation count (neq=4 for the 2D driver, ne3d=5 for the 3D one),
    ! not just in the face loop.
    subroutine update_solution(BigU, flux, ugrid, face, fconn, deltaU)
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(in)         :: BigU(:,:), flux(:,:)
        real(8), intent(out)        :: deltaU(:,:)
        integer                     :: i, nel, nff, CL, CR            ! For Looping over faces

        nel = ugrid%nel
        nff = ugrid%nff
        
        deltaU(:,:) = 0.0d0

        do i = 1,nff
            CL = fconn%CL(i)
            !print *, 'For face i',i, 'CL is ', CL
            CR = fconn%CR(i)

            ! All faces have a left cell. Not all faces have a right cell.
            ! Every face normal points from CL toward CR (outward at
            ! boundaries), so flux leaves CL and enters CR — no zone cases.
            deltaU(:,CL) = deltaU(:,CL) - flux(:,i)
            if (CR .gt. 0) deltaU(:,CR) = deltaU(:,CR) + flux(:,i)
        end do

            ! do i = 1, min(10, nel)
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
    ! from update_solution (so BigU^explicit = BigU + dt/V * duex), and A+/A-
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
    ! neq is the equation count (ne for the 2D driver, ne3d for 3D) --
    ! passed explicitly rather than taken from a module constant so this
    ! routine serves both without duplication.
    subroutine build_implicit_diag(ugrid, face, fconn, neq, Ap, Am, E_mat, dt, D)
        type(grid_t), intent(in) :: ugrid
        type(face_t),  intent(in) :: face
        type(face_conn_t),  intent(in) :: fconn
        integer, intent(in)         :: neq
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nff), Am(neq,neq,ugrid%nff)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nff), dt
        real(8), intent(out)        :: D(neq,neq,ugrid%nel)
        integer :: c, f, k, CL, CR
        real(8) :: Sfv

        D(:,:,:) = 0.0d0
        do c = 1, ugrid%nel
            do k = 1, neq
                D(k,k,c) = ugrid%vol(c) / dt
            end do
        end do

        do f = 1, ugrid%nff
            CL  = fconn%CL(f)
            CR  = fconn%CR(f)
            Sfv = face%ss(f)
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
    !   dU(0) = D^-1 duex
    !   dU(k) = D^-1 (duex - Offdiag * dU(k-1)),  k = 1..kmax
    ! Pure face loops: no structured indices needed.
    !----------------------------------------------------------------
    subroutine dplur_point(ugrid, face, fconn, neq, Ap, Am, E_mat, dt, kmax, duex, deltaU)
        type(grid_t), intent(in) :: ugrid
        type(face_t),  intent(in) :: face
        type(face_conn_t),  intent(in) :: fconn
        integer, intent(in)         :: neq
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nff), Am(neq,neq,ugrid%nff)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nff), dt
        integer, intent(in)         :: kmax
        real(8), intent(in)         :: duex(neq, ugrid%nel)
        real(8), intent(out)        :: deltaU(neq, ugrid%nel)

        real(8), allocatable :: D(:,:,:), Dinv(:,:,:), dU_old(:,:), rhs(:,:)
        integer :: c, f, k, CL, CR, ok
        real(8) :: Sfv

        allocate(D(neq,neq,ugrid%nel), Dinv(neq,neq,ugrid%nel))
        allocate(dU_old(neq,ugrid%nel), rhs(neq,ugrid%nel))

        call build_implicit_diag(ugrid, face, fconn, neq, Ap, Am, E_mat, dt, D)
        do c = 1, ugrid%nel
            call invert_block(neq, D(:,:,c), Dinv(:,:,c), ok)
            if (ok /= 0) then
                print *, 'ERROR: singular implicit diagonal block, cell', c
                stop 1
            end if
        end do

        ! k = 0: ignore all off-diagonal coupling
        do c = 1, ugrid%nel
            deltaU(:,c) = matmul(Dinv(:,:,c), duex(:,c))
        end do

        do k = 1, kmax
            dU_old(:,:) = deltaU(:,:)
            rhs(:,:) = duex(:,:)
            do f = 1, ugrid%nff
                if (face%ftype(f) /= 0) cycle     ! boundary faces are folded into D
                CL  = fconn%CL(f)
                CR  = fconn%CR(f)
                Sfv = face%ss(f)
                rhs(:,CL) = rhs(:,CL) - Sfv * matmul(Am(:,:,f), dU_old(:,CR))
                rhs(:,CR) = rhs(:,CR) + Sfv * matmul(Ap(:,:,f), dU_old(:,CL))
            end do
            do c = 1, ugrid%nel
                deltaU(:,c) = matmul(Dinv(:,:,c), rhs(:,c))
            end do
        end do

        deallocate(D, Dinv, dU_old, rhs)
    end subroutine dplur_point

    ! Block Thomas algorithm for  a_j x_{j-1} + b_j x_j + c_j x_{j+1} = r_j
    ! (a_1 and c_n are ignored/zero). Blocks are ne x ne.
    subroutine block_tridiag(neq, n, a, b, c, r, x)
        integer, intent(in)  :: neq, n
        real(8), intent(in)  :: a(neq,neq,n), b(neq,neq,n), c(neq,neq,n), r(neq,n)
        real(8), intent(out) :: x(neq,n)
        real(8) :: gam(neq,neq), ctil(neq,neq,n), dtil(neq,n), tmp(neq,neq)
        integer :: j, ok

        call invert_block(neq, b(:,:,1), gam, ok)
        if (ok /= 0) then
            print *, 'ERROR: singular pivot block in line solve, j=1'
            stop 1
        end if
        ctil(:,:,1) = matmul(gam, c(:,:,1))
        dtil(:,1)   = matmul(gam, r(:,1))

        do j = 2, n
            tmp = b(:,:,j) - matmul(a(:,:,j), ctil(:,:,j-1))
            call invert_block(neq, tmp, gam, ok)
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

    ! Invert a ne x ne block by Gauss-Jordan elimination with partial
    ! pivoting (works for any ne, unlike a hardcoded 4x4 adjugate).
    subroutine invert_block(neq, A, Ainv, info)
        integer, intent(in)  :: neq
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