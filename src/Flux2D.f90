module flux_inviscid
    use grid_io            ! <-- gives grid_t, face_t, face_conn_t
    use gradient_lsq      ! <-- LSQGradType (MUSCL slopes)
    use MUSCL_reconstruction
    use initial_cond
    implicit none

    contains

    subroutine makeghosts(ugrid, face, fconn, BigU, gamma, BigU_ghost, M, r0, P0, T0)
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(in)         :: BigU(ne, ugrid%nel), gamma, M
        real(8), intent(out)        :: BigU_ghost(ne, ugrid%nff)
        integer                     :: i, nif, nff, nbf, CL, CR
        real(8)                     :: nx, ny, Ucl(ne), r, u, v, E, p, c, un, uR, vR, u_in
        real(8)                     :: r0, P0, T0

        nff  = ugrid%nff
        nif = ugrid%nif
        nbf  = ugrid%nbf

        BigU_ghost(:,:) = 0.0d0
        ! open(unit=99, file='ghost_cells_iteration1.txt', status='replace', action='write')
        ! Loop through all boundary faces
        do i = nif+1, nff
            ! --- Unpack CL state ---
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            Ucl(:) = BigU(:, CL)

            r = Ucl(1)
            u = Ucl(2)/r
            v = Ucl(3)/r
            E = Ucl(4)
            p = (gamma-1d0)*(E - 0.5d0*r*(u*u + v*v))
            c = sqrt(gamma*p / r)

            ! compute normal component (no extra -1 here)
            un = u*nx + v*ny

            if (face%ftype(i) == 1) then
                ! Wall (inviscid slip, no-penetration)
                ! reflect normal component: uR = uL - 2*(uL·n)*n
                uR = u - 2d0*un*nx
                vR = v - 2d0*un*ny

                ! p is unchanged by reflection (speed is preserved), use interior p directly
                BigU_ghost(1, i) = r
                BigU_ghost(2, i) = r*uR
                BigU_ghost(3, i) = r*vR
                BigU_ghost(4, i) = p/(gamma-1d0) + 0.5d0*r*(uR*uR + vR*vR)

            elseif (face%ftype(i) == 2) then
                ! Inlet (unchanged) -- make sure r0,P0 are set
                u_in = M * sqrt(gamma * P0 / r0)
                BigU_ghost(1, i) = r0
                BigU_ghost(2, i) = r0 * u_in
                BigU_ghost(3, i) = 0.0d0
                BigU_ghost(4, i) = P0 / (gamma - 1) + 0.5d0 * r0 * u_in*u_in

            elseif (face%ftype(i) == 3) then
                BigU_ghost(:,i)  = Ucl(:)

            elseif (face%ftype(i) == 4) then
                ! No-slip adiabatic wall: reverse the FULL velocity so the
                ! face average is exactly zero (no-slip). Density and
                ! pressure are copied (dP/dn = 0), so the ghost T equals
                ! the interior T and the wall heat flux vanishes
                ! (adiabatic). |u| is preserved, so E is unchanged too.
                BigU_ghost(1, i) =  r
                BigU_ghost(2, i) = -Ucl(2)
                BigU_ghost(3, i) = -Ucl(3)
                BigU_ghost(4, i) =  E
            end if
        end do
    end subroutine

    subroutine implicit_BC(ugrid, face, fconn, cconn, E_mat)
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        type(cell_conn_t), intent(in)  :: cconn
        ! E_mat stores one ne x ne matrix per face; only boundary faces
        ! (nif+1..nff) are filled. NOTE: the dummy must span the full face
        ! range -- an explicit-shape dummy declared (nif+1:nff) silently
        ! re-maps onto the FIRST nff-nif slabs of the actual argument, so
        ! the boundary matrices would land on interior-face slots.
        real(8), intent(inout)      :: E_mat(ne, ne, ugrid%nff)
        integer                     :: i, nif, nff, nel, CL, CR, CLL, CRR
        integer                     :: fL, fR, fB, fT, fLL, fRR, fBB, fTT
        integer                     :: j
        real(8)                     :: nx, ny

        nff  = ugrid%nff
        nif = ugrid%nif
        nel  = ugrid%nel

        ! Loop through all boundary faces
        do i = nif+1, nff
            nx = face%nx(i)
            ny = face%ny(i)

            ! Now modify E_mat based on BC type
            if (face%ftype(i) == 1) then
                ! Wall BCs: zero normal fluxes -- reflect normal velocity
                E_mat(:,:,i) = 0.0d0
                E_mat(1,1,i) = 1.0d0
                E_mat(2,2,i) = 1.0d0 - 2.0d0 * nx * nx
                E_mat(2,3,i) = -2.0d0 * nx * ny
                E_mat(3,3,i) = 1.0d0 - 2.0d0 * ny * ny
                E_mat(3,2,i) = -2.0d0 * ny * nx
                E_mat(4,4,i) = 1.0d0
            elseif (face%ftype(i) == 2) then
                ! Inlet BCs: prescribe values -- zero the local matrix
                E_mat(:,:,i) = 0.0d0
            elseif (face%ftype(i) == 3) then
                ! Outlet BCs: zero gradient -- set local matrix to identity
                E_mat(:,:,i) = 0.0d0
                do j = 1, ne
                    E_mat(j,j,i) = 1.0d0
                end do
            elseif (face%ftype(i) == 4) then
                ! No-slip wall: ghost = (rho, -rho*u, -rho*v, E) exactly,
                ! so dU_ghost/dU is the constant diagonal (1,-1,-1,1).
                E_mat(:,:,i) = 0.0d0
                E_mat(1,1,i) =  1.0d0
                E_mat(2,2,i) = -1.0d0
                E_mat(3,3,i) = -1.0d0
                E_mat(4,4,i) =  1.0d0
            end if
        end do

    end subroutine

    ! subroutine MUSCL(BigU, gamma, ugrid, face, cconn, fconn, flux, M, BigU_ghost)
    !     implicit none
    !     type(grid_t), intent(in) :: ugrid
    !     type(face_t), intent(in)  :: face
    !     type(face_conn_t), intent(in)  :: fconn
    !     real(8), intent(inout)      :: BigU(4, ugrid%nel)
    !     real(8), intent(in)         :: gamma, M
    !     real(8), intent(out)        :: flux(4, ugrid%nff)
    !     real(8)                     :: phi(ugrid%nel), nx, ny, BigU_ghost(4, ugrid%nbf)
    !     integer:: i, nel, nff, CL, CR, limflag

    !     nel = ugrid%nel
    !     ! Allocate arrays for reconstructed interface states
    !     ! allocate(UL(3, N-1), UR(3, N-1))
    !     ! allocate(FL(3, N-1), FR(3, N-1))
    !     allocate(phi(4, nel))

    !     ! For now, just call MSW1
    !     call MSW1(BigU, gamma, ugrid, face, fconn, flux, M, BigU_ghost)

    !     call Limiter(ugrid, BigU, BigU_ghost, phi, limflag)

    !     ! Reconstruct Left and Right States at each face
    !     do i = 1, ugrid%nff
            
    !         nx = face%nx(i)
    !         ny = face%ny(i)
    !         CL = fconn%CL(i)
    !         CR = fconn%CR(i)
            
    !         !UL(k, i) = BigU(k, CL) + 
    !     end do

    ! end subroutine

    !----------------------------------------------------------------
    ! MSW1: compute face fluxes for all faces and return flux(:,f) for f = 1..nff
    ! This is the routine you can call from the main program.
    ! Inputs:
    !   BigU(4,nel)   - conserved variables per cell (nel = ugrid%nel)
    !   gamma     - gas constant
    !   ugrid     - contains vol, xce etc (used for sizes)
    !   face      - face geometry (Sf, nx, ny, ftype)
    !   fconn     - face connectivity (CL, CR)
    ! Output:
    !   flux(4,nff)   - face flux vector (already multiplied by face%ss(f))
    subroutine MSW1(BigU, gamma, ugrid, face, fconn, flux, M, BigU_ghost, Ap, Am, eps0_in)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(inout)      :: BigU(ne, ugrid%nel)
        real(8), intent(in)         :: gamma, M, BigU_ghost(ne, ugrid%nff)
        real(8), intent(in), optional :: eps0_in
        real(8), intent(out)        :: flux(ne, ugrid%nff), Ap(ne,ne,ugrid%nff), Am(ne,ne,ugrid%nff)

        real(8) ::  Ubl(ne, ugrid%nff), Ubr(ne,ugrid%nff), r(ugrid%nel), u(ugrid%nel), v(ugrid%nel), velmag(ugrid%nel)
        real(8) ::  E(ugrid%nel), p(ugrid%nel), c(ugrid%nel), ho(ugrid%nel), pgrad(ugrid%nff)
        real(8), allocatable :: wt(:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, nx, ny, Ucl(ne), Ucr(ne)
        real(8) :: rL, uvelL, vvelL, velmagL, EL, PL, c_soundL, hoL
        real(8) :: rR, uvelR, vvelR, velmagR, ER, PR, c_soundR, hoR

        ! Ghost cell values 
        real(8) :: rg, uvelg, vvelg, velmagg, Eg, Pg, cg, hog
        ! Integers
        integer :: i, nel, nff, CL, CR
        real(8) :: eps0

        ! Eigenvalue limiter (chapter Eq. 32): lam' = (lam +- sqrt(lam^2+eps^2))/2
        ! with eps = eps0 * a, a the LOCAL speed of sound and eps0 ~ 0.1-0.3.
        ! eps must scale with a: it keeps the u' eigenvalue (entropy/vorticity
        ! convection) away from zero in stagnation regions, where an unlimited
        ! split flux has no dissipation on those modes and the solution can go
        ! aphysical (this capped the implicit cylinder run near CFL ~ 80).
        ! For wall-bounded viscous runs this limiting must be kept SMALL:
        ! in a boundary layer u_n ~ 0, so the limited convective eigenvalue
        ! adds a dissipative flux ~ eps0*a*dU straight across the layer,
        ! which swamps the physical shear. eps0 is therefore an input
        ! (SolverParams%eps0); 0.3 (the historical hardwired value) stays
        ! the default for inviscid/blunt-body cases.
        eps0 = 0.3d0
        if (present(eps0_in)) eps0 = eps0_in

        nel = ugrid%nel
        nff = ugrid%nff

        allocate(wt(ugrid%nff))

        flux(:,:) = 0.0d0
        Ap(:,:,:) = 0.0d0
        Am(:,:,:) = 0.0d0

        ! Unwrap Primitives for blending
        do i = 1, nel
            r(i) = BigU(1,i)
            u(i) = BigU(2,i) / r(i)
            v(i) = BigU(3,i) / r(i)
            velmag(i) = sqrt(u(i)**2 + v(i)**2)
            E(i) = BigU(4,i)
            p(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma*p(i) / r(i))
            ho(i) = (E(i) + p(i)) / r(i)
        end do

        wt(:) = 0.0d0

        do i = 1, nff
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            ! Need to conditionally loop through faces to see if right cell exists
            ! Pressure Gradient for Weighting
            if (face%ftype(i) .eq. 0) then
                pgrad(i) = (p(CR) - p(CL)) / min(p(CR), p(CL))
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = BigU_ghost(:,i)
                ! print *, 'Density at face', i, 'is' , Ucr(1)

                rg = Ucr(1)
                uvelg = Ucr(2) / rg
                vvelg = Ucr(3) / rg
                velmagg = sqrt(uvelg**2 + vvelg**2)
                Eg = Ucr(4)
                Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
                cg = sqrt(gamma*Pg / rg)
                hog = (Eg + Pg) / rg
                pgrad(i) = (Pg - p(CL)) / min(Pg, p(CL))
            end if

            ! Get weight for every face
            wt(i) = 1.0d0 / (1.0d0 + pgrad(i)**2)
            !wt(i) = 1.0d0 - 0.5d0 * (1.0d0 / ((5.0d0 * pgrad(i))**2 + 1.0d0))            

            ! Blend Variables for Jacobians
            ! ----- blended left state for Jacobian A+ -----
            if (face%ftype(i) .eq. 0) then
                ! CR valid
                Ubl(:,i) = wt(i) * (BigU(:,CR) + BigU(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * BigU(:,CL)
            else
                ! use ghost for the right state in averaging
                Ubl(:,i) = wt(i) * (BigU_ghost(:,i) + BigU(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * BigU(:,CL)
            end if
            
            ! Unpack again with blended values
            rL = Ubl(1,i)
            uvelL = Ubl(2,i) / rL
            vvelL = Ubl(3,i) / rL
            velmagL = sqrt(uvelL**2 + vvelL**2)
            EL = Ubl(4,i)
            PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * velmagL**2)
            c_soundL = sqrt(gamma * PL / rL)
            hoL = (EL + PL) / rL

            unL = uvelL * nx + vvelL * ny

            ! ===============================
            !   Compute eigenvalues (+ branch)
            ! ===============================
            eps = eps0 * c_soundL
            lam = 0.5d0 * (unL        + sqrt(unL**2        + eps**2))
            lp  = 0.5d0 * (unL + c_soundL + sqrt((unL+c_soundL)**2 + eps**2))
            lm  = 0.5d0 * (unL - c_soundL + sqrt((unL-c_soundL)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            call SWJacobians(lam, lh, lt, uvelL, vvelL, c_soundL, hoL, gamma, Ap(:,:,i), nx, ny)

            ! Conditionally get right state.
            if (face%ftype(i) .eq. 0) then
                Ucr(:) = BigU(:,CR)
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = BigU_ghost(:,i)
            end if

            ! Need different blended variables for A_ * Ui+1 = flux+
            Ubr(:,i) = wt(i) * (Ucr(:) + BigU(:,CL)) / 2 + (1 - wt(i)) * Ucr(:)
            
            ! Unpack again with blended values
            rR = Ubr(1,i)
            uvelR = Ubr(2,i) / rR
            vvelR = Ubr(3,i) / rR
            velmagR = sqrt(uvelR**2 + vvelR**2)
            ER = Ubr(4,i)
            PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * velmagR**2)
            c_soundR = sqrt(gamma * PR / rR)
            hoR = (ER + PR) / rR

            unR = uvelR * nx + vvelR * ny
            
            ! Now need to do right cells
            ! ===============================
            !   Compute eigenvalues (− branch)
            ! ===============================
            eps = eps0 * c_soundR
            lam = 0.5d0 * (unR            - sqrt(unR**2         + eps**2))
            lp  = 0.5d0 * (unR + c_soundR - sqrt((unR+c_soundR)**2 + eps**2))
            lm  = 0.5d0 * (unR - c_soundR - sqrt((unR-c_soundR)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

            call SWJacobians(lam, lh, lt, uvelR, vvelR, c_soundR, hoR, gamma, Am(:,:,i), nx, ny)

            flux(:,i) = (matmul(Ap(:,:,i), BigU(:,CL)) + matmul(Am(:,:,i), Ucr(:))) * Face%ss(i)

            ! Walls, slip (1) or no-slip (4): the inviscid flux reduces to
            ! the pressure flux either way (no penetration); the no-slip
            ! physics enters through the viscous flux and its ghost state.
            if (face%ftype(i) == 1 .or. face%ftype(i) == 4) then
                flux(1,i) = 0.0d0
                flux(2,i) = PL*nx*Face%ss(i)
                flux(3,i) = PL*ny*Face%ss(i)
                flux(4,i) = PL * (uvelL*nx + vvelL*ny) * Face%ss(i)  ! = p*un, should be ~0 at a wall

                ! Keep the stored Jacobians consistent with the flux the
                ! wall face actually uses: Ap <- d(F_wall)/dU of the same
                ! blended left state, Am <- 0. The implicit diagonal then
                ! linearizes the true RHS (D += Sf*(Ap + Am*E) reduces to
                ! Sf*Ap_wall), which matters once V/dt no longer dominates
                ! at high CFL.
                call wall_flux_jacobian(rL, uvelL, vvelL, PL, unL, nx, ny, gamma, Ap(:,:,i))
                Am(:,:,i) = 0.0d0
            end if
            ! !write(99, *) 'Face ', i, ': flux=', flux(:,i), 'ftype =', face%ftype(i), 'zone', face%zn(i)
            ! write(99, *) 'Face ', i, 'Magnitude of Unit Normal =', sqrt(nx**2 + ny**2), nx, ny
            ! !write(99, *) 'Face ', i, ': ftype =', face%ftype(i), 'zone', face%zn(i)

        end do
        !close(99)

        deallocate(wt)

    end subroutine

! Add to TwoD_SS module
    subroutine MSW1_MUSCL(BigU, gamma, ugrid, face, fconn, lsq, flux, M, BigU_ghost, Ap, Am, limiter_type, muscl_order, eps0_in)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        type(LSQGradType), intent(in) :: lsq
        real(8), intent(inout)      :: BigU(ne, ugrid%nel)
        real(8), intent(in)         :: gamma, M, BigU_ghost(ne, ugrid%nff)
        real(8), intent(in), optional :: eps0_in
        real(8), intent(out)        :: flux(ne, ugrid%nff), Ap(ne,ne,ugrid%nff), Am(ne,ne,ugrid%nff)
        integer, intent(in)         :: limiter_type, muscl_order

        real(8), allocatable :: UL(:,:), UR(:,:)
        real(8) :: W_L(ne), W_R(ne) ! Primitives for Jacobian
        real(8) :: eps, lam, lp, lm, lt, lh, nx, ny, unL, unR
        integer :: i, nff

        nff = ugrid%nff
        eps = 0.30d0    ! relative limiter eps0; helpers scale it by the local sound speed
        if (present(eps0_in)) eps = eps0_in
        
        allocate(UL(ne, nff), UR(ne, nff))
        
        ! 1. Perform MUSCL reconstruction
        !    (Returns Conserved UL, UR, but uses Primitives internally;
        !     slopes from the Stage 5 WLSQ gradient operator)
        call MUSCL_reconstruct(BigU, BigU_ghost, ugrid, face, fconn, lsq, UL, UR, limiter_type, muscl_order)
        
        ! 2. Apply Boundary Conditions to UR (Ghost Cells)
        do i = ugrid%nif+1, nff
            UR(:,i) = BigU_ghost(:,i)
        end do
        
        ! 3. Compute Fluxes
        do i = 1, nff
            nx = face%nx(i)
            ny = face%ny(i)
            
            ! --- FLUX SPLITTING: flux = A+(UL)*UL + A-(UR)*UR ---

            ! A. Left State (UL is Conserved) -> Need Primitives for Jacobian A+
            call cons_to_prim_single(UL(:,i), gamma, W_L)
            
            ! Unpack Primitives for Jacobian helper
            unL = W_L(2)*nx + W_L(3)*ny
            call compute_eigenvalues(unL, W_L(4), W_L(1), gamma, eps, lam, lp, lm)
            
            ! Geometric terms for Jacobian
            lt = 0.5d0 * (lp - lm)
            lh = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            ! Calculate Ho (Total Enthalpy)
            ! ho = (E + p) / rho.  Note: UL(4) is E.
            call SWJacobians(lam, lh, lt, W_L(2), W_L(3), sqrt(gamma*W_L(4)/W_L(1)), &
                             (UL(4,i) + W_L(4))/W_L(1), gamma, Ap(:,:,i), nx, ny)

            ! B. Right State (UR is Conserved) -> Need Primitives for Jacobian A-
            call cons_to_prim_single(UR(:,i), gamma, W_R)
            
            unR = W_R(2)*nx + W_R(3)*ny
            
            ! Note: Negative eigenvalues logic is handled inside SWJacobians 
            ! if you pass the generic eigenvalues, but usually, we calculate 
            ! the negative split specifically. Assuming standard SW:
            call compute_eigenvalues_neg(unR, W_R(4), W_R(1), gamma, eps, lam, lp, lm)

            lt = 0.5d0 * (lp - lm)
            lh = 0.5d0 * (lp + lm - 2.0d0 * lam)

            call SWJacobians(lam, lh, lt, W_R(2), W_R(3), sqrt(gamma*W_R(4)/W_R(1)), &
                             (UR(4,i) + W_R(4))/W_R(1), gamma, Am(:,:,i), nx, ny)

            ! C. Final Flux Summation
            flux(:,i) = (matmul(Ap(:,:,i), UL(:,i)) + matmul(Am(:,:,i), UR(:,i))) * face%ss(i)
            
            ! Wall Boundary Overwrite (Momentum flux is just Pressure * Normal)
            ! -- slip (1) and no-slip (4) walls share the inviscid pressure flux
            if (face%ftype(i) == 1 .or. face%ftype(i) == 4) then
                flux(1,i) = 0.0d0
                flux(2,i) = W_L(4) * nx * face%ss(i)
                flux(3,i) = W_L(4) * ny * face%ss(i)
                flux(4,i) = W_L(4) * (W_L(2)*nx + W_L(3)*ny) * face%ss(i)  ! = p*un, should be ~0 at slip wall

                ! Same LHS/RHS consistency as in MSW1: store the exact
                ! Jacobian of this pressure flux, not the SW split one.
                call wall_flux_jacobian(W_L(1), W_L(2), W_L(3), W_L(4), &
                                        W_L(2)*nx + W_L(3)*ny, nx, ny, gamma, Ap(:,:,i))
                Am(:,:,i) = 0.0d0
            end if
        end do
        
        deallocate(UL, UR)
        
    end subroutine MSW1_MUSCL

    ! Helper for eigenvalues to keep code clean.
    ! eps0 is the RELATIVE eigenvalue limiter (chapter Eq. 32): the actual
    ! limiter is eps = eps0 * a with a the local speed of sound.
    subroutine compute_eigenvalues(un, p, rho, gamma, eps0, lam, lp, lm)
        real(8), intent(in) :: un, p, rho, gamma, eps0
        real(8), intent(out) :: lam, lp, lm
        real(8) :: c, eps
        c = sqrt(gamma * p / rho)
        eps = eps0 * c
        ! Positive Split (Steger-Warming)
        lam = 0.5d0 * (un + sqrt(un**2 + eps**2))
        lp  = 0.5d0 * (un + c + sqrt((un+c)**2 + eps**2))
        lm  = 0.5d0 * (un - c + sqrt((un-c)**2 + eps**2))
    end subroutine

    subroutine compute_eigenvalues_neg(un, p, rho, gamma, eps0, lam, lp, lm)
        real(8), intent(in) :: un, p, rho, gamma, eps0
        real(8), intent(out) :: lam, lp, lm
        real(8) :: c, eps
        c = sqrt(gamma * p / rho)
        eps = eps0 * c
        ! Negative Split
        lam = 0.5d0 * (un - sqrt(un**2 + eps**2))
        lp  = 0.5d0 * (un + c - sqrt((un+c)**2 + eps**2))
        lm  = 0.5d0 * (un - c - sqrt((un-c)**2 + eps**2))
    end subroutine

    ! Exact Jacobian of the inviscid slip-wall flux
    !   F_wall = (0, p nx, p ny, p un)
    ! with respect to the conserved state (rho, rho u, rho v, E):
    !   dP/dU  = (gamma-1) * (|u|^2/2, -u, -v, 1)
    !   dun/dU = (-un/rho, nx/rho, ny/rho, 0)
    ! (per unit face area; the caller's diagonal assembly multiplies by Sf)
    subroutine wall_flux_jacobian(r, u, v, p, un, nx, ny, gamma, A)
        implicit none
        real(8), intent(in)  :: r, u, v, p, un, nx, ny, gamma
        real(8), intent(out) :: A(ne,ne)
        real(8) :: dPdU(ne), dundU(ne)

        dPdU(1) = (gamma - 1.0d0) * 0.5d0 * (u*u + v*v)
        dPdU(2) = -(gamma - 1.0d0) * u
        dPdU(3) = -(gamma - 1.0d0) * v
        dPdU(4) =  (gamma - 1.0d0)

        dundU(1) = -un / r
        dundU(2) =  nx / r
        dundU(3) =  ny / r
        dundU(4) =  0.0d0

        A(1,:) = 0.0d0
        A(2,:) = nx * dPdU(:)
        A(3,:) = ny * dPdU(:)
        A(4,:) = un * dPdU(:) + p * dundU(:)
    end subroutine wall_flux_jacobian

    subroutine SWJacobians(lam, lh, lt, u, v, c, ho, gamma, A, nx, ny)
        implicit none
        real(8), intent(in)  :: lam, lh, lt, u, v, c, ho, gamma
        real(8), intent(in)  :: nx, ny          ! FACE NORMALS, NOT NUMBERS OF CELLS
        real(8), intent(out) :: A(ne,ne)
        real(8) :: un
        real(8) :: term1l(ne,1), term1r(1,ne)
        real(8) :: term2l(ne,1), term2r(1,ne), id(ne,ne)
        integer :: i

        ! MAKE SURE NX AND NY CALLED HERE REFER TO FACE NORMALS

        un = u*nx + v*ny   ! normal velocity
        !print *, c
        
        ! Construct Matrices
        term1l(1,1) = (lh) / (c**2)
        term1l(2,1) = (u * lh + c * nx * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(3,1) = (v * lh + c * ny * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(4,1) = (ho * lh   + un * c * lt) / (c**2)

        ! First term, second matrix for multiplication.
        ! NOT CONFIDENT HERE
        term1r(1,1) = (gamma - 1.0d0) * (0.5d0 * (u**2+v**2))
        term1r(1,2) = -u * (gamma - 1.0d0)
        term1r(1,3) = -v * (gamma - 1.0d0)
        term1r(1,4) = (gamma - 1.0d0)

        ! Second term, first matrix
        term2l(1,1) = lt / c
        term2l(2,1) = u * lt / c + nx * lh
        term2l(3,1) = v * lt / c + ny * lh
        term2l(4,1) = ho * lt / c   + un * lh

        ! Second term, second matrix
        term2r(1,1) = -un
        term2r(1,2) = nx
        term2r(1,3) = ny
        term2r(1,4) = 0.0d0

        id = 0.0d0
        do i = 1,ne
            id(i,i) = 1.0d0
        end do

        A(:,:) = matmul(term1l, term1r) + matmul(term2l, term2r) + lam * id(:,:)
        
    end subroutine

    subroutine cons2prim(BigU, gamma, ugrid, face, r, u, v, velmag, E, p, c, ho)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        real(8), intent(in)  :: BigU(ne,ugrid%nel), gamma
        real(8), intent(out) :: r(ugrid%nel), u(ugrid%nel), v(ugrid%nel), velmag(ugrid%nel), E(ugrid%nel), p(ugrid%nel), c(ugrid%nel), ho(ugrid%nel)
        integer :: i, nel

        nel = ugrid%nel

        do i = 1, nel
            r(i) = BigU(1,i)
            u(i) = BigU(2,i) / r(i)
            v(i) = BigU(3,i) / r(i)
            velmag(i) = sqrt(u(i)**2 + v(i)**2)
            E(i) = BigU(4,i)
            p(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma * p(i) / r(i))
            ho(i) = (E(i) + p(i)) / r(i)
        end do

    end subroutine

    ! Single-state conserved -> primitive conversion.
    ! BigU = (rho, rho*u, rho*v, E)  ->  W = (rho, u, v, p)
    ! Reconstructed from the array version cons2prim above (same EOS/formulas).
    subroutine cons_to_prim_single(BigU, gamma, W)
        implicit none
        real(8), intent(in)  :: BigU(ne), gamma
        real(8), intent(out) :: W(ne)
        real(8) :: r, u, v, E, velmag2

        r    = BigU(1)
        u = BigU(2) / r
        v = BigU(3) / r
        E    = BigU(4)
        velmag2 = u*u + v*v

        W(1) = r
        W(2) = u
        W(3) = v
        W(4) = (gamma - 1.0d0) * (E - 0.5d0 * r * velmag2)   ! Pressure

    end subroutine cons_to_prim_single

end module flux_inviscid