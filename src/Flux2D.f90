module TwoD_SS
    use makegrid          ! <-- gives UGridType, FaceType, FaceConn
    use gradient_lsq      ! <-- LSQGradType (MUSCL slopes)
    use MUSCL_reconstruction
    use initial_cond
    implicit none

    contains

    subroutine makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(neq, ugrid%nc), gamma, M
        real(8), intent(out)        :: Ug(neq, ugrid%nf)
        integer                     :: i, nif, nf, ng, CL, CR
        real(8)                     :: nx, ny, Ucl(neq), r, uvel, vvel, E, P, c, un, uR, vR, u_in
        real(8)                     :: r0, P0, T0

        nf  = ugrid%nf
        nif = ugrid%nif
        ng  = ugrid%ng

        Ug(:,:) = 0.0d0
        ! open(unit=99, file='ghost_cells_iteration1.txt', status='replace', action='write')
        ! Loop through all boundary faces
        do i = nif+1, nf
            ! --- Unpack CL state ---
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            Ucl(:) = U(:, CL)

            r = Ucl(1)
            uvel = Ucl(2)/r
            vvel = Ucl(3)/r
            E = Ucl(4)
            P = (gamma-1d0)*(E - 0.5d0*r*(uvel*uvel + vvel*vvel))
            c = sqrt(gamma*P / r)

            ! compute normal component (no extra -1 here)
            un = uvel*nx + vvel*ny

            if (face%ftype(i) == 1) then
                ! Wall (inviscid slip, no-penetration)
                ! reflect normal component: uR = uL - 2*(uL·n)*n
                uR = uvel - 2d0*un*nx
                vR = vvel - 2d0*un*ny

                ! P is unchanged by reflection (speed is preserved), use interior P directly
                Ug(1, i) = r
                Ug(2, i) = r*uR
                Ug(3, i) = r*vR
                Ug(4, i) = P/(gamma-1d0) + 0.5d0*r*(uR*uR + vR*vR)

            elseif (face%ftype(i) == 2) then
                ! Inlet (unchanged) -- make sure r0,P0 are set
                u_in = M * sqrt(gamma * P0 / r0)
                Ug(1, i) = r0
                Ug(2, i) = r0 * u_in
                Ug(3, i) = 0.0d0
                Ug(4, i) = P0 / (gamma - 1) + 0.5d0 * r0 * u_in*u_in

            elseif (face%ftype(i) == 3) then
                Ug(:,i)  = Ucl(:)

            elseif (face%ftype(i) == 4) then
                ! No-slip adiabatic wall: reverse the FULL velocity so the
                ! face average is exactly zero (no-slip). Density and
                ! pressure are copied (dP/dn = 0), so the ghost T equals
                ! the interior T and the wall heat flux vanishes
                ! (adiabatic). |u| is preserved, so E is unchanged too.
                Ug(1, i) =  r
                Ug(2, i) = -Ucl(2)
                Ug(3, i) = -Ucl(3)
                Ug(4, i) =  E
            end if
        end do
    end subroutine

    subroutine implicit_BC(ugrid, face, fconn, cconn, E_mat)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(CellConn), intent(in)  :: cconn
        ! E_mat stores one neq x neq matrix per face; only boundary faces
        ! (nif+1..nf) are filled. NOTE: the dummy must span the full face
        ! range -- an explicit-shape dummy declared (nif+1:nf) silently
        ! re-maps onto the FIRST nf-nif slabs of the actual argument, so
        ! the boundary matrices would land on interior-face slots.
        real(8), intent(inout)      :: E_mat(neq, neq, ugrid%nf)
        integer                     :: i, nif, nf, nc, CL, CR, CLL, CRR
        integer                     :: fL, fR, fB, fT, fLL, fRR, fBB, fTT
        integer                     :: j
        real(8)                     :: nx, ny

        nf  = ugrid%nf
        nif = ugrid%nif
        nc  = ugrid%nc

        ! Loop through all boundary faces
        do i = nif+1, nf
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
                do j = 1, neq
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

    ! subroutine MUSCL(U, gamma, ugrid, face, cconn, fconn, F, M, Ug)
    !     implicit none
    !     type(UGridType), intent(in) :: ugrid
    !     type(FaceType), intent(in)  :: face
    !     type(FaceConn), intent(in)  :: fconn
    !     real(8), intent(inout)      :: U(4, ugrid%nc)
    !     real(8), intent(in)         :: gamma, M
    !     real(8), intent(out)        :: F(4, ugrid%nf)
    !     real(8)                     :: phi(ugrid%nc), nx, ny, Ug(4, ugrid%ng)
    !     integer:: i, nc, nf, CL, CR, limflag

    !     nc = ugrid%nc
    !     ! Allocate arrays for reconstructed interface states
    !     ! allocate(UL(3, N-1), UR(3, N-1))
    !     ! allocate(FL(3, N-1), FR(3, N-1))
    !     allocate(phi(4, nc))

    !     ! For now, just call MSW1
    !     call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug)

    !     call Limiter(ugrid, U, Ug, phi, limflag)

    !     ! Reconstruct Left and Right States at each face
    !     do i = 1, ugrid%nf
            
    !         nx = face%nx(i)
    !         ny = face%ny(i)
    !         CL = fconn%CL(i)
    !         CR = fconn%CR(i)
            
    !         !UL(k, i) = U(k, CL) + 
    !     end do

    ! end subroutine

    !----------------------------------------------------------------
    ! MSW1: compute face fluxes for all faces and return F(:,f) for f = 1..nf
    ! This is the routine you can call from the main program.
    ! Inputs:
    !   U(4,nc)   - conserved variables per cell (nc = ugrid%nc)
    !   gamma     - gas constant
    !   ugrid     - contains vol, xce etc (used for sizes)
    !   face      - face geometry (Sf, nx, ny, ftype)
    !   fconn     - face connectivity (CL, CR)
    ! Output:
    !   F(4,nf)   - face flux vector (already multiplied by face%Sf(f))
    subroutine MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am, eps0_in)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(inout)      :: U(neq, ugrid%nc)
        real(8), intent(in)         :: gamma, M, Ug(neq, ugrid%nf)
        real(8), intent(in), optional :: eps0_in
        real(8), intent(out)        :: F(neq, ugrid%nf), Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf)

        real(8) ::  Ubl(neq, ugrid%nf), Ubr(neq,ugrid%nf), r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8) ::  E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc), pgrad(ugrid%nf)
        real(8), allocatable :: wt(:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, nx, ny, Ucl(neq), Ucr(neq)
        real(8) :: rL, uvelL, vvelL, velmagL, EL, PL, c_soundL, hoL
        real(8) :: rR, uvelR, vvelR, velmagR, ER, PR, c_soundR, hoR

        ! Ghost cell values 
        real(8) :: rg, uvelg, vvelg, velmagg, Eg, Pg, cg, hog
        ! Integers
        integer :: i, nc, nf, CL, CR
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

        nc = ugrid%nc
        nf = ugrid%nf

        allocate(wt(ugrid%nf))

        F(:,:) = 0.0d0
        Ap(:,:,:) = 0.0d0
        Am(:,:,:) = 0.0d0

        ! Unwrap Primitives for blending
        do i = 1, nc
            r(i) = U(1,i)
            uvel(i) = U(2,i) / r(i)
            vvel(i) = U(3,i) / r(i)
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = U(4,i)
            P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma*P(i) / r(i))
            ho(i) = (E(i) + P(i)) / r(i)
        end do

        wt(:) = 0.0d0

        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            ! Need to conditionally loop through faces to see if right cell exists
            ! Pressure Gradient for Weighting
            if (face%ftype(i) .eq. 0) then
                pgrad(i) = (P(CR) - P(CL)) / min(P(CR), P(CL))
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = Ug(:,i)
                ! print *, 'Density at face', i, 'is' , Ucr(1)

                rg = Ucr(1)
                uvelg = Ucr(2) / rg
                vvelg = Ucr(3) / rg
                velmagg = sqrt(uvelg**2 + vvelg**2)
                Eg = Ucr(4)
                Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
                cg = sqrt(gamma*Pg / rg)
                hog = (Eg + Pg) / rg
                pgrad(i) = (Pg - P(CL)) / min(Pg, P(CL))
            end if

            ! Get weight for every face
            wt(i) = 1.0d0 / (1.0d0 + pgrad(i)**2)
            !wt(i) = 1.0d0 - 0.5d0 * (1.0d0 / ((5.0d0 * pgrad(i))**2 + 1.0d0))            

            ! Blend Variables for Jacobians
            ! ----- blended left state for Jacobian A+ -----
            if (face%ftype(i) .eq. 0) then
                ! CR valid
                Ubl(:,i) = wt(i) * (U(:,CR) + U(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * U(:,CL)
            else
                ! use ghost for the right state in averaging
                Ubl(:,i) = wt(i) * (Ug(:,i) + U(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * U(:,CL)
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
                Ucr(:) = U(:,CR)
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = Ug(:,i)
            end if

            ! Need different blended variables for A_ * Ui+1 = F+
            Ubr(:,i) = wt(i) * (Ucr(:) + U(:,CL)) / 2 + (1 - wt(i)) * Ucr(:)
            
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

            F(:,i) = (matmul(Ap(:,:,i), U(:,CL)) + matmul(Am(:,:,i), Ucr(:))) * Face%Sf(i)

            ! Walls, slip (1) or no-slip (4): the inviscid flux reduces to
            ! the pressure flux either way (no penetration); the no-slip
            ! physics enters through the viscous flux and its ghost state.
            if (face%ftype(i) == 1 .or. face%ftype(i) == 4) then
                F(1,i) = 0.0d0
                F(2,i) = PL*nx*Face%Sf(i)
                F(3,i) = PL*ny*Face%Sf(i)
                F(4,i) = PL * (uvelL*nx + vvelL*ny) * Face%Sf(i)  ! = P*un, should be ~0 at a wall

                ! Keep the stored Jacobians consistent with the flux the
                ! wall face actually uses: Ap <- d(F_wall)/dU of the same
                ! blended left state, Am <- 0. The implicit diagonal then
                ! linearizes the true RHS (D += Sf*(Ap + Am*E) reduces to
                ! Sf*Ap_wall), which matters once V/dt no longer dominates
                ! at high CFL.
                call wall_flux_jacobian(rL, uvelL, vvelL, PL, unL, nx, ny, gamma, Ap(:,:,i))
                Am(:,:,i) = 0.0d0
            end if
            ! !write(99, *) 'Face ', i, ': F=', F(:,i), 'ftype =', face%ftype(i), 'zone', face%zn(i)
            ! write(99, *) 'Face ', i, 'Magnitude of Unit Normal =', sqrt(nx**2 + ny**2), nx, ny
            ! !write(99, *) 'Face ', i, ': ftype =', face%ftype(i), 'zone', face%zn(i)

        end do
        !close(99)

        deallocate(wt)

    end subroutine

! Add to TwoD_SS module
    subroutine MSW1_MUSCL(U, gamma, ugrid, face, fconn, lsq, F, M, Ug, Ap, Am, limiter_type, muscl_order, eps0_in)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(LSQGradType), intent(in) :: lsq
        real(8), intent(inout)      :: U(neq, ugrid%nc)
        real(8), intent(in)         :: gamma, M, Ug(neq, ugrid%nf)
        real(8), intent(in), optional :: eps0_in
        real(8), intent(out)        :: F(neq, ugrid%nf), Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf)
        integer, intent(in)         :: limiter_type, muscl_order

        real(8), allocatable :: UL(:,:), UR(:,:)
        real(8) :: W_L(neq), W_R(neq) ! Primitives for Jacobian
        real(8) :: eps, lam, lp, lm, lt, lh, nx, ny, unL, unR
        integer :: i, nf

        nf = ugrid%nf
        eps = 0.30d0    ! relative limiter eps0; helpers scale it by the local sound speed
        if (present(eps0_in)) eps = eps0_in
        
        allocate(UL(neq, nf), UR(neq, nf))
        
        ! 1. Perform MUSCL reconstruction
        !    (Returns Conserved UL, UR, but uses Primitives internally;
        !     slopes from the Stage 5 WLSQ gradient operator)
        call MUSCL_reconstruct(U, Ug, ugrid, face, fconn, lsq, UL, UR, limiter_type, muscl_order)
        
        ! 2. Apply Boundary Conditions to UR (Ghost Cells)
        do i = ugrid%nif+1, nf
            UR(:,i) = Ug(:,i)
        end do
        
        ! 3. Compute Fluxes
        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            
            ! --- FLUX SPLITTING: F = A+(UL)*UL + A-(UR)*UR ---

            ! A. Left State (UL is Conserved) -> Need Primitives for Jacobian A+
            call cons_to_prim_single(UL(:,i), gamma, W_L)
            
            ! Unpack Primitives for Jacobian helper
            unL = W_L(2)*nx + W_L(3)*ny
            call compute_eigenvalues(unL, W_L(4), W_L(1), gamma, eps, lam, lp, lm)
            
            ! Geometric terms for Jacobian
            lt = 0.5d0 * (lp - lm)
            lh = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            ! Calculate Ho (Total Enthalpy)
            ! ho = (E + P) / rho.  Note: UL(4) is E.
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
            F(:,i) = (matmul(Ap(:,:,i), UL(:,i)) + matmul(Am(:,:,i), UR(:,i))) * face%Sf(i)
            
            ! Wall Boundary Overwrite (Momentum flux is just Pressure * Normal)
            ! -- slip (1) and no-slip (4) walls share the inviscid pressure flux
            if (face%ftype(i) == 1 .or. face%ftype(i) == 4) then
                F(1,i) = 0.0d0
                F(2,i) = W_L(4) * nx * face%Sf(i)
                F(3,i) = W_L(4) * ny * face%Sf(i)
                F(4,i) = W_L(4) * (W_L(2)*nx + W_L(3)*ny) * face%Sf(i)  ! = P*un, should be ~0 at slip wall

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
    subroutine compute_eigenvalues(un, P, rho, gamma, eps0, lam, lp, lm)
        real(8), intent(in) :: un, P, rho, gamma, eps0
        real(8), intent(out) :: lam, lp, lm
        real(8) :: c, eps
        c = sqrt(gamma * P / rho)
        eps = eps0 * c
        ! Positive Split (Steger-Warming)
        lam = 0.5d0 * (un + sqrt(un**2 + eps**2))
        lp  = 0.5d0 * (un + c + sqrt((un+c)**2 + eps**2))
        lm  = 0.5d0 * (un - c + sqrt((un-c)**2 + eps**2))
    end subroutine

    subroutine compute_eigenvalues_neg(un, P, rho, gamma, eps0, lam, lp, lm)
        real(8), intent(in) :: un, P, rho, gamma, eps0
        real(8), intent(out) :: lam, lp, lm
        real(8) :: c, eps
        c = sqrt(gamma * P / rho)
        eps = eps0 * c
        ! Negative Split
        lam = 0.5d0 * (un - sqrt(un**2 + eps**2))
        lp  = 0.5d0 * (un + c - sqrt((un+c)**2 + eps**2))
        lm  = 0.5d0 * (un - c - sqrt((un-c)**2 + eps**2))
    end subroutine

    ! Exact Jacobian of the inviscid slip-wall flux
    !   F_wall = (0, P nx, P ny, P un)
    ! with respect to the conserved state (rho, rho u, rho v, E):
    !   dP/dU  = (gamma-1) * (|u|^2/2, -u, -v, 1)
    !   dun/dU = (-un/rho, nx/rho, ny/rho, 0)
    ! (per unit face area; the caller's diagonal assembly multiplies by Sf)
    subroutine wall_flux_jacobian(r, uvel, vvel, P, un, nx, ny, gamma, A)
        implicit none
        real(8), intent(in)  :: r, uvel, vvel, P, un, nx, ny, gamma
        real(8), intent(out) :: A(neq,neq)
        real(8) :: dPdU(neq), dundU(neq)

        dPdU(1) = (gamma - 1.0d0) * 0.5d0 * (uvel*uvel + vvel*vvel)
        dPdU(2) = -(gamma - 1.0d0) * uvel
        dPdU(3) = -(gamma - 1.0d0) * vvel
        dPdU(4) =  (gamma - 1.0d0)

        dundU(1) = -un / r
        dundU(2) =  nx / r
        dundU(3) =  ny / r
        dundU(4) =  0.0d0

        A(1,:) = 0.0d0
        A(2,:) = nx * dPdU(:)
        A(3,:) = ny * dPdU(:)
        A(4,:) = un * dPdU(:) + P * dundU(:)
    end subroutine wall_flux_jacobian

    subroutine SWJacobians(lam, lh, lt, uvel, vvel, c, ho, gamma, A, nx, ny)
        implicit none
        real(8), intent(in)  :: lam, lh, lt, uvel, vvel, c, ho, gamma
        real(8), intent(in)  :: nx, ny          ! FACE NORMALS, NOT NUMBERS OF CELLS
        real(8), intent(out) :: A(neq,neq)
        real(8) :: un
        real(8) :: term1l(neq,1), term1r(1,neq)
        real(8) :: term2l(neq,1), term2r(1,neq), id(neq,neq)
        integer :: i

        ! MAKE SURE NX AND NY CALLED HERE REFER TO FACE NORMALS

        un = uvel*nx + vvel*ny   ! normal velocity
        !print *, c
        
        ! Construct Matrices
        term1l(1,1) = (lh) / (c**2)
        term1l(2,1) = (uvel * lh + c * nx * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(3,1) = (vvel * lh + c * ny * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(4,1) = (ho * lh   + un * c * lt) / (c**2)

        ! First term, second matrix for multiplication.
        ! NOT CONFIDENT HERE
        term1r(1,1) = (gamma - 1.0d0) * (0.5d0 * (uvel**2+vvel**2))
        term1r(1,2) = -uvel * (gamma - 1.0d0)
        term1r(1,3) = -vvel * (gamma - 1.0d0)
        term1r(1,4) = (gamma - 1.0d0)

        ! Second term, first matrix
        term2l(1,1) = lt / c
        term2l(2,1) = uvel * lt / c + nx * lh
        term2l(3,1) = vvel * lt / c + ny * lh
        term2l(4,1) = ho * lt / c   + un * lh

        ! Second term, second matrix
        term2r(1,1) = -un
        term2r(1,2) = nx
        term2r(1,3) = ny
        term2r(1,4) = 0.0d0

        id = 0.0d0
        do i = 1,neq
            id(i,i) = 1.0d0
        end do

        A(:,:) = matmul(term1l, term1r) + matmul(term2l, term2r) + lam * id(:,:)
        
    end subroutine

    subroutine cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        real(8), intent(in)  :: U(neq,ugrid%nc), gamma
        real(8), intent(out) :: r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc), E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc)
        integer :: i, nc

        nc = ugrid%nc

        do i = 1, nc
            r(i) = U(1,i)
            uvel(i) = U(2,i) / r(i)
            vvel(i) = U(3,i) / r(i)
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = U(4,i)
            P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma * P(i) / r(i))
            ho(i) = (E(i) + P(i)) / r(i)
        end do

    end subroutine

    ! Single-state conserved -> primitive conversion.
    ! U = (rho, rho*u, rho*v, E)  ->  W = (rho, u, v, P)
    ! Reconstructed from the array version cons2prim above (same EOS/formulas).
    subroutine cons_to_prim_single(U, gamma, W)
        implicit none
        real(8), intent(in)  :: U(neq), gamma
        real(8), intent(out) :: W(neq)
        real(8) :: r, uvel, vvel, E, velmag2

        r    = U(1)
        uvel = U(2) / r
        vvel = U(3) / r
        E    = U(4)
        velmag2 = uvel*uvel + vvel*vvel

        W(1) = r
        W(2) = uvel
        W(3) = vvel
        W(4) = (gamma - 1.0d0) * (E - 0.5d0 * r * velmag2)   ! Pressure

    end subroutine cons_to_prim_single

end module TwoD_SS