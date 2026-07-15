!======================================================================
! 3D viscous face fluxes (Phase 3 Session 3), M-matrix formulation
! extending flux_viscous (viscflux.f90) with w and z. Stress tensor and
! heat flux derived and verified against the 2D M-matrices (exact
! reduction at w=0, d/dz=0) before implementation -- see the Session 3
! derivation.
!
!   Fv_x = Mxx dW/dx + Mxy dW/dy + Mxz dW/dz
!   Fv_y = Myx dW/dx + Myy dW/dy + Myz dW/dz
!   Fv_z = Mzx dW/dx + Mzy dW/dy + Mzz dW/dz
!   Fv_n = Fv_x nx + Fv_y ny + Fv_z nz
!
! W = (rho, u, v, w, T); column 1 is identically zero (no mass viscous
! flux, no density-gradient dependence), same as the 2D module.
!
! Gradient reconstruction is intentionally NOT the 2D module's WLSQ
! scheme (that requires the general unstructured stencil this project's
! 3D path deliberately avoids -- see recon_muscl3d). Instead:
!   1. Cell-centered Green-Gauss gradients via three direction-explicit
!      loops (one per face%idir family), each face scattering its
!      face-averaged value * face normal * face area into its CL cell
!      (outward) and subtracting from its CR cell (inward) -- the same
!      loop-over-faces/accumulate-into-CL/subtract-from-CR idiom the
!      residual assembly itself uses (CLAUDE.md).
!   2. Face gradients: average of the two neighbor cells' Green-Gauss
!      gradients, with the SAME deferred face-normal correction the 2D
!      module uses (replace the e-component with the compact two-point
!      difference) -- this half is structurally unchanged from 2D,
!      just carrying a 3-component gradient and a 4th primitive (T
!      stays at slot 4, w is new at slot 3... see wc ordering below).
!
! Modes (imode): 1 = thin-layer (project gf onto the face normal before
! the M contraction), 2 = full Navier-Stokes (full 3-component gradient).
!======================================================================
module flux_viscous_3d
    use grid_io
    use flux_inviscid_3d, only: ne3d
    use flux_viscous, only: viscosity
    implicit none

    contains

    !------------------------------------------------------------------
    ! The nine M matrices of the 3D viscous flux, W = (rho,u,v,w,T).
    ! Derived (Session 3) from the Newtonian stress tensor
    !   tau_ij = mu(du_i/dx_j + du_j/dx_i) + lam delta_ij (div u)
    ! and Fourier heat flux q_i = -k dT/dx_i (folded into the energy row
    ! as +k dT/dx_i since Fv_energy = u.tau - q). Verified to reduce
    ! exactly to the existing 2D visc_M_matrices at w=0, d/dz=0.
    !------------------------------------------------------------------
    subroutine visc_M_matrices3d(uf, vf, wf, mu, lam, kcond, &
                                  Mxx, Mxy, Mxz, Myx, Myy, Myz, Mzx, Mzy, Mzz)
        real(8), intent(in)  :: uf, vf, wf, mu, lam, kcond
        real(8), intent(out) :: Mxx(ne3d,ne3d), Mxy(ne3d,ne3d), Mxz(ne3d,ne3d)
        real(8), intent(out) :: Myx(ne3d,ne3d), Myy(ne3d,ne3d), Myz(ne3d,ne3d)
        real(8), intent(out) :: Mzx(ne3d,ne3d), Mzy(ne3d,ne3d), Mzz(ne3d,ne3d)
        real(8) :: lam2mu

        lam2mu = lam + 2.0d0*mu

        Mxx = 0.0d0;  Mxy = 0.0d0;  Mxz = 0.0d0
        Myx = 0.0d0;  Myy = 0.0d0;  Myz = 0.0d0
        Mzx = 0.0d0;  Mzy = 0.0d0;  Mzz = 0.0d0

        ! Fv_x = (0, txx, txy, txz, u*txx + v*txy + w*txz + k dT/dx)
        Mxx(2,2) = lam2mu                  ! txx <- du/dx
        Mxx(3,3) = mu                      ! txy <- dv/dx
        Mxx(4,4) = mu                      ! txz <- dw/dx
        Mxx(5,2) = uf*lam2mu;  Mxx(5,3) = vf*mu;  Mxx(5,4) = wf*mu;  Mxx(5,5) = kcond

        Mxy(2,3) = lam                     ! txx <- dv/dy
        Mxy(3,2) = mu                      ! txy <- du/dy
        Mxy(5,2) = vf*mu;  Mxy(5,3) = uf*lam

        Mxz(2,4) = lam                     ! txx <- dw/dz
        Mxz(4,2) = mu                      ! txz <- du/dz
        Mxz(5,2) = wf*mu;  Mxz(5,4) = uf*lam

        ! Fv_y = (0, txy, tyy, tyz, u*txy + v*tyy + w*tyz + k dT/dy)
        Myx(2,3) = mu                      ! txy <- dv/dx
        Myx(3,2) = lam                     ! tyy <- du/dx
        Myx(5,2) = vf*lam;  Myx(5,3) = uf*mu

        Myy(2,2) = mu                      ! txy <- du/dy
        Myy(3,3) = lam2mu                  ! tyy <- dv/dy
        Myy(4,4) = mu                      ! tyz <- dw/dy
        Myy(5,2) = uf*mu;  Myy(5,3) = vf*lam2mu;  Myy(5,4) = wf*mu;  Myy(5,5) = kcond

        Myz(3,4) = lam                     ! tyy <- dw/dz
        Myz(4,3) = mu                      ! tyz <- dv/dz
        Myz(5,3) = wf*mu;  Myz(5,4) = vf*lam

        ! Fv_z = (0, txz, tyz, tzz, u*txz + v*tyz + w*tzz + k dT/dz)
        Mzx(2,4) = mu                      ! txz <- dw/dx
        Mzx(4,2) = lam                     ! tzz <- du/dx
        Mzx(5,2) = wf*lam;  Mzx(5,4) = uf*mu

        Mzy(3,4) = mu                      ! tyz <- dw/dy
        Mzy(4,3) = lam                     ! tzz <- dv/dy
        Mzy(5,3) = wf*lam;  Mzy(5,4) = vf*mu

        Mzz(2,2) = mu                      ! txz <- du/dz
        Mzz(3,3) = mu                      ! tyz <- dv/dz
        Mzz(4,4) = lam2mu                  ! tzz <- dw/dz
        Mzz(5,2) = uf*mu;  Mzz(5,3) = vf*mu;  Mzz(5,4) = wf*lam2mu;  Mzz(5,5) = kcond

    end subroutine visc_M_matrices3d

    !------------------------------------------------------------------
    ! Viscous flux for every face of a 3D (or 1-cell-thick-in-k
    ! extruded) mesh.
    !   BigU       : conserved cell states (ne3d, nel)
    !   BigU_ghost : ghost states at boundary faces (from set_bc_ghost3d)
    !   imode      : 1 = thin-layer, 2 = full Navier-Stokes
    !   flux_v     : viscous flux * face area, in the +n (CL->CR) direction
    !------------------------------------------------------------------
    subroutine viscFlux3d(ugrid, face, fconn, BigU, BigU_ghost, gamma, &
                          visc_law, mu0, Pr, imode, flux_v)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        real(8), intent(in)  :: BigU(ne3d, ugrid%nel), BigU_ghost(ne3d, ugrid%nff)
        real(8), intent(in)  :: gamma, mu0, Pr
        integer, intent(in)  :: visc_law, imode
        real(8), intent(out) :: flux_v(ne3d, ugrid%nff)

        ! Gradient variable list: u, v, w, T
        integer, parameter :: nvg = 4
        real(8), allocatable :: wc(:,:)             ! (nvg, nel)
        real(8), allocatable :: gradc(:,:,:)        ! (3, nvg, nel) Green-Gauss cell gradients
        real(8), allocatable :: wghost(:,:)         ! (nvg, nff)

        real(8) :: cp, r, p
        real(8) :: WL(nvg), WR(nvg), Wface(nvg), gbar(3,nvg), gf(3,nvg)
        real(8) :: xl(3), xr(3), dxv(3), ds, ev(3)
        real(8) :: corr, gn
        real(8) :: uf, vf, wf, Tf, mu, lam, kcond
        real(8) :: Mxx(ne3d,ne3d), Mxy(ne3d,ne3d), Mxz(ne3d,ne3d)
        real(8) :: Myx(ne3d,ne3d), Myy(ne3d,ne3d), Myz(ne3d,ne3d)
        real(8) :: Mzx(ne3d,ne3d), Mzy(ne3d,ne3d), Mzz(ne3d,ne3d)
        real(8) :: gxvec(ne3d), gyvec(ne3d), gzvec(ne3d)
        real(8) :: nvec(3), contrib(3,nvg)
        integer :: c, f, k, CL, CR, fam

        cp = gamma * Rgas / (gamma - 1.0d0)

        allocate(wc(nvg, ugrid%nel), gradc(3, nvg, ugrid%nel), wghost(nvg, ugrid%nff))

        do c = 1, ugrid%nel
            r       = BigU(1,c)
            wc(1,c) = BigU(2,c) / r
            wc(2,c) = BigU(3,c) / r
            wc(3,c) = BigU(4,c) / r
            p       = (gamma - 1.0d0) * (BigU(5,c) &
                      - 0.5d0 * r * (wc(1,c)**2 + wc(2,c)**2 + wc(3,c)**2))
            wc(4,c) = p / (r * Rgas)
        end do

        do f = ugrid%nif+1, ugrid%nff
            r          = BigU_ghost(1,f)
            wghost(1,f) = BigU_ghost(2,f) / r
            wghost(2,f) = BigU_ghost(3,f) / r
            wghost(3,f) = BigU_ghost(4,f) / r
            p           = (gamma - 1.0d0) * (BigU_ghost(5,f) &
                          - 0.5d0 * r * (wghost(1,f)**2 + wghost(2,f)**2 + wghost(3,f)**2))
            wghost(4,f) = p / (r * Rgas)
        end do

        !==============================================================
        ! Cell-centered Green-Gauss gradients: three direction-explicit
        ! loops, one per face family, each face scattering its
        ! contribution into CL (outward normal) and CR (inward normal).
        !==============================================================
        gradc(:,:,:) = 0.0d0
        do fam = 1, 3
            do f = 1, ugrid%nff
                if (face%idir(f) /= fam) cycle
                CL = fconn%CL(f)
                CR = fconn%CR(f)
                nvec = (/ face%nx(f), face%ny(f), face%nz(f) /)

                if (face%ftype(f) == 0) then
                    Wface(:) = 0.5d0 * (wc(:,CL) + wc(:,CR))
                else
                    Wface(:) = 0.5d0 * (wc(:,CL) + wghost(:,f))
                end if

                do k = 1, nvg
                    contrib(:,k) = Wface(k) * nvec(:) * face%ss(f)
                end do

                gradc(:,:,CL) = gradc(:,:,CL) + contrib(:,:)
                if (face%ftype(f) == 0) gradc(:,:,CR) = gradc(:,:,CR) - contrib(:,:)
            end do
        end do
        do c = 1, ugrid%nel
            gradc(:,:,c) = gradc(:,:,c) / ugrid%vol(c)
        end do

        !==============================================================
        ! Single loop over all faces: face gradient (average + deferred
        ! normal correction) then M-matrix contraction.
        !==============================================================
        flux_v(:,:) = 0.0d0

        do f = 1, ugrid%nff
            CL = fconn%CL(f)
            CR = fconn%CR(f)

            WL(:) = wc(:,CL)
            xl(:) = ugrid%xce(:,CL)

            if (face%ftype(f) == 0) then
                WR(:)     = wc(:,CR)
                xr(:)     = ugrid%xce(:,CR)
                gbar(:,:) = 0.5d0 * (gradc(:,:,CL) + gradc(:,:,CR))
            else
                WR(:)     = wghost(:,f)
                xr(:)     = 2.0d0 * face%xcf(:,f) - xl(:)
                gbar(:,:) = gradc(:,:,CL)
            end if

            dxv(:) = xr(:) - xl(:)
            ds     = sqrt(sum(dxv**2))
            ev(:)  = dxv(:) / ds

            do k = 1, nvg
                corr = (WR(k) - WL(k)) / ds - dot_product(gbar(:,k), ev)
                gf(:,k) = gbar(:,k) + corr * ev(:)
            end do

            if (imode == 1) then
                do k = 1, nvg
                    gn = gf(1,k)*face%nx(f) + gf(2,k)*face%ny(f) + gf(3,k)*face%nz(f)
                    gf(1,k) = gn * face%nx(f)
                    gf(2,k) = gn * face%ny(f)
                    gf(3,k) = gn * face%nz(f)
                end do
            end if

            uf    = 0.5d0 * (WL(1) + WR(1))
            vf    = 0.5d0 * (WL(2) + WR(2))
            wf    = 0.5d0 * (WL(3) + WR(3))
            Tf    = 0.5d0 * (WL(4) + WR(4))
            mu    = viscosity(Tf, visc_law, mu0)
            lam   = -2.0d0/3.0d0 * mu
            kcond = mu * cp / Pr

            call visc_M_matrices3d(uf, vf, wf, mu, lam, kcond, &
                                    Mxx, Mxy, Mxz, Myx, Myy, Myz, Mzx, Mzy, Mzz)

            ! dW/dx, dW/dy, dW/dz in full W = (rho,u,v,w,T) ordering;
            ! the rho slot multiplies the zero first column of every M.
            gxvec = (/ 0.0d0, gf(1,1), gf(1,2), gf(1,3), gf(1,4) /)
            gyvec = (/ 0.0d0, gf(2,1), gf(2,2), gf(2,3), gf(2,4) /)
            gzvec = (/ 0.0d0, gf(3,1), gf(3,2), gf(3,3), gf(3,4) /)

            flux_v(:,f) = ( (matmul(Mxx,gxvec) + matmul(Mxy,gyvec) + matmul(Mxz,gzvec)) * face%nx(f) &
                           + (matmul(Myx,gxvec) + matmul(Myy,gyvec) + matmul(Myz,gzvec)) * face%ny(f) &
                           + (matmul(Mzx,gxvec) + matmul(Mzy,gyvec) + matmul(Mzz,gzvec)) * face%nz(f) ) &
                           * face%ss(f)
        end do

        deallocate(wc, gradc, wghost)
    end subroutine viscFlux3d

end module flux_viscous_3d
