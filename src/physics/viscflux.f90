!======================================================================
! Viscous face fluxes (Stage 6), rebuilt from the M/N Jacobian
! formulation of the hypersonic-CFD chapter (Candler, Subbareddy,
! Nompelis; Eq. 53) / Wright-Candler-Bose (L, N viscous Jacobians).
!
! The 2D viscous flux vectors are linear in the gradients of the
! primitive vector W = (rho, u, v, T):
!
!     Fv_x = Mxx dW/dx + Mxy dW/dy
!     Fv_y = Myx dW/dx + Myy dW/dy
!
! where the M matrices carry the transport coefficients and the
! face velocity (for the stress work terms). The face flux is the
! normal contraction
!
!     Fv_n = Fv_x nx + Fv_y ny .
!
! Face gradients come from the Stage 5 weighted least-squares cell
! gradients with a deferred (face-normal) correction: the component
! of the averaged cell gradient along the cell-center-to-cell-center
! direction e is replaced by the compact two-point difference,
!
!     grad_f = gbar + [ (W_R - W_L)/ds - gbar.e ] e ,
!
! which keeps the compact coupling (no odd-even decoupling) and is
! exact for linear W on arbitrary (skewed, stretched) faces. This is
! the correction the chapter recommends for viscous terms on
! stretched grids (Kim et al.).
!
! Modes (imode = SolverParams%ivisc):
!   1 = thin-layer: the face gradient is projected onto the face
!       normal first, so the contraction reduces to  M'(n) dW/dn
!       with M' = Mxx nx^2 + (Mxy+Myx) nx ny + Myy ny^2.
!   2 = full Navier-Stokes: the full face gradient is used.
! Both share one code path; only the gradient fed to the contraction
! differs. A future implicit stage reuses visc_M_matrices for the
! M d/dn(N dU) LHS Jacobians (chapter Eq. 53).
!
! Conventions (no zone-conditional logic anywhere):
!   - Every face normal points CL -> CR, outward at boundaries
!     (Stage 1 convention). The baseline code's "flip dW/dn on zones
!     1 and 3" patch compensated for the old inconsistent normals and
!     is obsolete at the root.
!   - Boundary states come exclusively from the ghost array BigU_ghost built
!     by set_bc_ghost (BC physics lives there, not here). The ghost
!     centroid is the CL centroid reflected through the face center.
!   - flux_v(:,f) is the viscous flux in the +n direction times the face
!     area. The caller subtracts it from the inviscid flux:
!     F_total = F_inviscid - flux_v (update_solution then applies the
!     CL/CR signs as for any face flux).
!======================================================================
module flux_viscous
    use mesh_types
    use grad_lsq
    implicit none

contains

    !------------------------------------------------------------------
    ! Molecular viscosity law.
    !   visc_law = 0 : constant, mu = mu0 (validation cases)
    !   visc_law = 1 : Sutherland for air, mu0 ignored
    !------------------------------------------------------------------
    function viscosity(T, visc_law, mu0) result(mu)
        real(8), intent(in) :: T, mu0
        integer, intent(in) :: visc_law
        real(8)             :: mu
        real(8), parameter  :: mu_ref = 1.458d-6   ! kg/(m s K^0.5)
        real(8), parameter  :: S_suth = 110.4d0    ! K

        if (visc_law == 0) then
            mu = mu0
        else
            mu = mu_ref * T * sqrt(T) / (T + S_suth)
        end if
    end function viscosity

    !------------------------------------------------------------------
    ! The four M matrices of the viscous flux written as
    !   Fv_x = Mxx dW/dx + Mxy dW/dy,  Fv_y = Myx dW/dx + Myy dW/dy,
    ! W = (rho, u, v, T). Column 1 (rho) is identically zero: the
    ! viscous flux has no mass component and no density-gradient
    ! dependence. uf, vf are the face velocities entering the stress
    ! work terms; lam = -2/3 mu (Stokes), kcond = mu cp / Pr.
    ! Public so a later implicit stage can build the thin-layer
    ! Jacobian M'(n) = Mxx nx^2 + (Mxy+Myx) nx ny + Myy ny^2 from the
    ! same source (chapter Eq. 53).
    !------------------------------------------------------------------
    subroutine visc_M_matrices(uf, vf, mu, lam, kcond, Mxx, Mxy, Myx, Myy)
        real(8), intent(in)  :: uf, vf, mu, lam, kcond
        real(8), intent(out) :: Mxx(ne,ne), Mxy(ne,ne)
        real(8), intent(out) :: Myx(ne,ne), Myy(ne,ne)

        Mxx = 0.0d0;  Mxy = 0.0d0;  Myx = 0.0d0;  Myy = 0.0d0

        ! Fv_x: (0, tau_xx, tau_xy, u tau_xx + v tau_xy + k dT/dx)
        Mxx(2,2) = lam + 2.0d0*mu          ! tau_xx <- du/dx
        Mxx(3,3) = mu                      ! tau_xy <- dv/dx
        Mxx(4,2) = uf * (lam + 2.0d0*mu)
        Mxx(4,3) = vf * mu
        Mxx(4,4) = kcond

        Mxy(2,3) = lam                     ! tau_xx <- dv/dy
        Mxy(3,2) = mu                      ! tau_xy <- du/dy
        Mxy(4,2) = vf * mu
        Mxy(4,3) = uf * lam

        ! Fv_y: (0, tau_xy, tau_yy, u tau_xy + v tau_yy + k dT/dy)
        Myx(2,3) = mu                      ! tau_xy <- dv/dx
        Myx(3,2) = lam                     ! tau_yy <- du/dx
        Myx(4,2) = vf * lam
        Myx(4,3) = uf * mu

        Myy(2,2) = mu                      ! tau_xy <- du/dy
        Myy(3,3) = lam + 2.0d0*mu          ! tau_yy <- dv/dy
        Myy(4,2) = uf * mu
        Myy(4,3) = vf * (lam + 2.0d0*mu)
        Myy(4,4) = kcond
    end subroutine visc_M_matrices

    !------------------------------------------------------------------
    ! N = dW/dU: Jacobian of the primitive vector W = (rho, u, v, T)
    ! with respect to the conserved vector BigU = (rho, rho u, rho v, E).
    ! Needed for the viscous flux linearization dFv ~ M d/dn(N dU)
    ! (chapter Eq. 53 / Wright-Candler-Bose L,N matrices).
    !------------------------------------------------------------------
    subroutine visc_N_matrix(Uc, gamma, N)
        real(8), intent(in)  :: Uc(ne), gamma
        real(8), intent(out) :: N(ne,ne)
        real(8) :: r, u, v, gm1

        r   = Uc(1)
        u   = Uc(2) / r
        v   = Uc(3) / r
        gm1 = gamma - 1.0d0

        N(:,:) = 0.0d0
        N(1,1) = 1.0d0

        N(2,1) = -u / r
        N(2,2) = 1.0d0 / r
        N(3,1) = -v / r
        N(3,3) = 1.0d0 / r

        ! T = p/(rho Rgas), p = (gamma-1)(E - 0.5 rho |u|^2):
        !   dT/dU = dP/dU/(rho Rgas) - (T/rho) e1,
        !   dP/dU = (gamma-1)(|u|^2/2, -u, -v, 1),  T/rho = p/(rho^2 Rgas)
        ! which combine to dT/dU1 = (gamma-1)(|u|^2 - E/rho)/(rho Rgas).
        N(4,1) = gm1 * ( (u*u + v*v) - Uc(4)/r ) / (r * Rgas)
        N(4,2) = -gm1 * u / (r * Rgas)
        N(4,3) = -gm1 * v / (r * Rgas)
        N(4,4) =  gm1     / (r * Rgas)
    end subroutine visc_N_matrix

    !------------------------------------------------------------------
    ! Viscous contribution to the implicit split-flux Jacobians
    ! (chapter Eq. 53; Wright-Candler-Bose "A~ = A+- -+ L").
    !
    ! The compact (thin-layer) part of the face viscous flux is
    !     Fv_f ~ Mn * (W_R - W_L)/ds,   Mn = Mxx nx^2 + (Mxy+Myx) nx ny
    !                                        + Myy ny^2 ,
    ! with ds the CL->CR centroid distance, so with F_total = F - flux_v:
    !     d(F_total)/dU_L = Ap + Mn N_L / ds
    !     d(F_total)/dU_R = Am - Mn N_R / ds
    ! Transport coefficients are frozen at their face values
    ! (Tysinger-Caughey linearization). Per unit face area: the
    ! implicit assembly multiplies by Sf, exactly as for Ap/Am.
    ! Boundary faces get the same treatment with the ghost as the
    ! right state; the chain rule through dU_ghost = E dU_CL is
    ! applied by build_implicit_diag's existing Am*E fold-in.
    !------------------------------------------------------------------
    subroutine add_visc_jacobians(ugrid, face, fconn, BigU, BigU_ghost, gamma, &
                                  visc_law, mu0, Pr, Ap, Am)
        type(grid_t), intent(in)    :: ugrid
        type(face_t),  intent(in)    :: face
        type(face_conn_t),  intent(in)    :: fconn
        real(8), intent(in)            :: BigU(ne, ugrid%nel), BigU_ghost(ne, ugrid%nff)
        real(8), intent(in)            :: gamma, mu0, Pr
        integer, intent(in)            :: visc_law
        real(8), intent(inout)         :: Ap(ne,ne,ugrid%nff), Am(ne,ne,ugrid%nff)

        real(8) :: cp, ds, nx, ny
        real(8) :: UR_st(ne), rl, rr, ul, vl, ur, vr, Pl, Prs, Tl, Tr
        real(8) :: uf, vf, Tf, mu, lam, kcond
        real(8) :: Mxx(ne,ne), Mxy(ne,ne), Myx(ne,ne), Myy(ne,ne)
        real(8) :: Mn(ne,ne), NL(ne,ne), NR(ne,ne)
        integer :: f, CL, CR

        cp = gamma * Rgas / (gamma - 1.0d0)

        do f = 1, ugrid%nff
            CL = fconn%CL(f)
            CR = fconn%CR(f)
            nx = face%nx(f)
            ny = face%ny(f)

            if (face%ftype(f) == 0) then
                UR_st(:) = BigU(:,CR)
                ds = sqrt( (ugrid%xce(1,CR) - ugrid%xce(1,CL))**2 &
                         + (ugrid%xce(2,CR) - ugrid%xce(2,CL))**2 )
            else
                ! Ghost centroid = CL centroid reflected through the
                ! face center (same convention as viscFlux).
                UR_st(:) = BigU_ghost(:,f)
                ds = 2.0d0 * sqrt( (face%xcf(1,f) - ugrid%xce(1,CL))**2 &
                                 + (face%xcf(2,f) - ugrid%xce(2,CL))**2 )
            end if

            ! Face-averaged velocity/temperature -> transport coefficients
            rl = BigU(1,CL)
            ul = BigU(2,CL)/rl
            vl = BigU(3,CL)/rl
            Pl = (gamma-1.0d0)*(BigU(4,CL) - 0.5d0*rl*(ul*ul + vl*vl))
            Tl = Pl / (rl * Rgas)

            rr  = UR_st(1)
            ur  = UR_st(2)/rr
            vr  = UR_st(3)/rr
            Prs = (gamma-1.0d0)*(UR_st(4) - 0.5d0*rr*(ur*ur + vr*vr))
            Tr  = Prs / (rr * Rgas)

            uf = 0.5d0*(ul + ur)
            vf = 0.5d0*(vl + vr)
            Tf = 0.5d0*(Tl + Tr)

            mu    = viscosity(Tf, visc_law, mu0)
            lam   = -2.0d0/3.0d0 * mu
            kcond = mu * cp / Pr

            call visc_M_matrices(uf, vf, mu, lam, kcond, Mxx, Mxy, Myx, Myy)
            Mn = Mxx*nx*nx + (Mxy + Myx)*nx*ny + Myy*ny*ny

            call visc_N_matrix(BigU(:,CL), gamma, NL)
            call visc_N_matrix(UR_st,   gamma, NR)

            Ap(:,:,f) = Ap(:,:,f) + matmul(Mn, NL) / ds
            Am(:,:,f) = Am(:,:,f) - matmul(Mn, NR) / ds
        end do
    end subroutine add_visc_jacobians

    !------------------------------------------------------------------
    ! Viscous flux for every face.
    !   BigU      : conserved cell states
    !   BigU_ghost     : ghost states at boundary faces (from set_bc_ghost)
    !   lsq    : Stage 5 WLSQ gradient geometry (lsq_grad_setup)
    !   imode  : 1 = thin-layer, 2 = full Navier-Stokes
    !   flux_v     : viscous flux * face area, in the +n (CL->CR) direction
    !------------------------------------------------------------------
    subroutine viscFlux(ugrid, face, fconn, lsq, BigU, BigU_ghost, gamma, &
                        visc_law, mu0, Pr, imode, flux_v)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        type(grad_work_t), intent(in)  :: lsq
        real(8), intent(in)  :: BigU(ne, ugrid%nel), BigU_ghost(ne, ugrid%nff)
        real(8), intent(in)  :: gamma, mu0, Pr
        integer, intent(in)  :: visc_law, imode
        real(8), intent(out) :: flux_v(ne, ugrid%nff)

        ! Cell primitives and their WLSQ gradients. Indexed by a small
        ! "gradient variable" list (u, v, T) so a 3D/thermochemistry
        ! pass extends it by adding entries, not new code paths.
        integer, parameter :: nvg = 3               ! u, v, T
        real(8), allocatable :: wc(:,:)             ! (nvg, nc)
        real(8), allocatable :: gc(:,:,:)           ! (ngdim, nvg, nc)

        real(8) :: cp, r, p
        real(8) :: WL(nvg), WR(nvg), gbar(ngdim,nvg), gf(ngdim,nvg)
        real(8) :: xl(ngdim), xr(ngdim), dxv(ngdim), ds, ev(ngdim)
        real(8) :: corr, gn
        real(8) :: uf, vf, Tf, mu, lam, kcond
        real(8) :: Mxx(ne,ne), Mxy(ne,ne), Myx(ne,ne), Myy(ne,ne)
        real(8) :: gxvec(ne), gyvec(ne)
        integer :: c, f, k, CL, CR

        cp = gamma * Rgas / (gamma - 1.0d0)

        allocate(wc(nvg, ugrid%nel), gc(ngdim, nvg, ugrid%nel))

        do c = 1, ugrid%nel
            r        = BigU(1,c)
            wc(1,c)  = BigU(2,c) / r
            wc(2,c)  = BigU(3,c) / r
            p        = (gamma - 1.0d0) * (BigU(4,c) &
                       - 0.5d0 * r * (wc(1,c)**2 + wc(2,c)**2))
            wc(3,c)  = p / (r * Rgas)
        end do

        do k = 1, nvg
            call lsq_grad_scalar(ugrid, face, fconn, lsq, wc(k,:), gc(:,k,:))
        end do

        flux_v(:,:) = 0.0d0

        do f = 1, ugrid%nff
            CL = fconn%CL(f)
            CR = fconn%CR(f)

            WL(:) = wc(:,CL)
            xl(:) = ugrid%xce(:,CL)

            if (face%ftype(f) == 0) then
                ! Interior: right state and gradient from CR
                WR(:)     = wc(:,CR)
                xr(:)     = ugrid%xce(:,CR)
                gbar(:,:) = 0.5d0 * (gc(:,:,CL) + gc(:,:,CR))
            else
                ! Boundary: right state from the ghost array; ghost
                ! centroid = CL centroid reflected through the face
                ! center. One-sided (CL) gradient for the average.
                r     = BigU_ghost(1,f)
                WR(1) = BigU_ghost(2,f) / r
                WR(2) = BigU_ghost(3,f) / r
                p     = (gamma - 1.0d0) * (BigU_ghost(4,f) &
                        - 0.5d0 * r * (WR(1)**2 + WR(2)**2))
                WR(3) = p / (r * Rgas)
                xr(1) = 2.0d0 * face%xcf(1,f) - xl(1)
                xr(2) = 2.0d0 * face%xcf(2,f) - xl(2)
                gbar(:,:) = gc(:,:,CL)
            end if

            dxv(:) = xr(:) - xl(:)
            ds     = sqrt(sum(dxv**2))
            ev(:)  = dxv(:) / ds

            ! Deferred correction: replace the e-component of the
            ! averaged gradient with the compact difference.
            do k = 1, nvg
                corr = (WR(k) - WL(k)) / ds - dot_product(gbar(:,k), ev)
                gf(:,k) = gbar(:,k) + corr * ev(:)
            end do

            ! Thin-layer: keep only the face-normal part of the
            ! gradient, so the M contraction reduces to M'(n) dW/dn.
            if (imode == 1) then
                do k = 1, nvg
                    gn = gf(1,k)*face%nx(f) + gf(2,k)*face%ny(f)
                    gf(1,k) = gn * face%nx(f)
                    gf(2,k) = gn * face%ny(f)
                end do
            end if

            ! Face-averaged velocity/temperature and transport
            uf    = 0.5d0 * (WL(1) + WR(1))
            vf    = 0.5d0 * (WL(2) + WR(2))
            Tf    = 0.5d0 * (WL(3) + WR(3))
            mu    = viscosity(Tf, visc_law, mu0)
            lam   = -2.0d0/3.0d0 * mu
            kcond = mu * cp / Pr

            call visc_M_matrices(uf, vf, mu, lam, kcond, Mxx, Mxy, Myx, Myy)

            ! dW/dx, dW/dy in full W = (rho, u, v, T) ordering; the
            ! rho slot multiplies the zero first column of every M.
            gxvec = (/ 0.0d0, gf(1,1), gf(1,2), gf(1,3) /)
            gyvec = (/ 0.0d0, gf(2,1), gf(2,2), gf(2,3) /)

            flux_v(:,f) = ( (matmul(Mxx, gxvec) + matmul(Mxy, gyvec)) * face%nx(f) &
                      + (matmul(Myx, gxvec) + matmul(Myy, gyvec)) * face%ny(f) ) &
                      * face%ss(f)
        end do

        deallocate(wc, gc)
    end subroutine viscFlux

end module flux_viscous
