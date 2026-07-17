module flux_inviscid_3d
    ! 3D modified Steger-Warming inviscid flux, per the derivation in
    ! Candler, Subbareddy, Nompelis, "CFD Methods for Hypersonic Flows and
    ! Aerothermodynamics", Section II.B, eq. (17)-(23) (already stated for
    ! 3D in the reference). This module is intentionally kept separate from
    ! flux_inviscid (Flux2D.f90, ne=4) rather than bumping the shared `ne`
    ! parameter -- see Phase 3 Session 2 discussion: bumping ne to 5 would
    ! silently break every 2D call site that hardcodes index 4 as Energy
    ! (initial_cond.f90, timestep.f90, viscflux.f90, main.f90), which are
    ! out of scope for this session. The full ne: 4->5 migration is
    ! deferred to the "wire 3D into main.f90" session.
    use mesh_types
    use flux_inviscid, only: compute_eigenvalues, compute_eigenvalues_neg
    implicit none

    ! Number of conserved equations for the 3D path: rho, rho*u, rho*v,
    ! rho*w, E. Primitive layout used throughout this module/recon_muscl3d
    ! is W = (rho, u, v, w, p) -- pressure is the LAST slot (index ne3d),
    ! not a hardcoded 4, precisely so this constant is the only place the
    ! equation count lives.
    integer, parameter, public :: ne3d = 5

    contains

    !----------------------------------------------------------------
    ! Ghost states for 3D BCs -- 3D counterpart of set_bc_ghost (Flux2D.f90).
    ! Wall reflection now reflects the full 3-component normal velocity,
    ! which also correctly implements the k=1/Nz+1 symmetry BC that
    ! extrude_3d assigns ftype=1 (nx=ny=0, nz=+-1 there: only w reflects).
    !----------------------------------------------------------------
    subroutine set_bc_ghost3d(ugrid, face, fconn, BigU, gamma, BigU_ghost, M, r0, P0, T0)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(face_conn_t), intent(in)  :: fconn
        real(8), intent(in)         :: BigU(ne3d, ugrid%nel), gamma, M
        real(8), intent(out)        :: BigU_ghost(ne3d, ugrid%nff)
        integer                     :: i, nif, nff, CL
        real(8)                     :: nx, ny, nz, Ucl(ne3d), r, u, v, w, E, p, un, uR, vR, wR, u_in
        real(8)                     :: r0, P0, T0

        nff  = ugrid%nff
        nif = ugrid%nif

        BigU_ghost(:,:) = 0.0d0

        do i = nif+1, nff
            nx = face%nx(i);  ny = face%ny(i);  nz = face%nz(i)
            CL = fconn%CL(i)
            Ucl(:) = BigU(:, CL)

            r = Ucl(1)
            u = Ucl(2)/r
            v = Ucl(3)/r
            w = Ucl(4)/r
            E = Ucl(5)
            p = (gamma-1d0)*(E - 0.5d0*r*(u*u + v*v + w*w))

            un = u*nx + v*ny + w*nz

            if (face%ftype(i) == 1) then
                ! Wall (inviscid slip / symmetry, no-penetration):
                ! reflect the normal component only.
                uR = u - 2d0*un*nx
                vR = v - 2d0*un*ny
                wR = w - 2d0*un*nz

                BigU_ghost(1, i) = r
                BigU_ghost(2, i) = r*uR
                BigU_ghost(3, i) = r*vR
                BigU_ghost(4, i) = r*wR
                BigU_ghost(5, i) = p/(gamma-1d0) + 0.5d0*r*(uR*uR + vR*vR + wR*wR)

            elseif (face%ftype(i) == 2) then
                ! Inlet: uniform freestream along x, matching set_bc_ghost.
                u_in = M * sqrt(gamma * P0 / r0)
                BigU_ghost(1, i) = r0
                BigU_ghost(2, i) = r0 * u_in
                BigU_ghost(3, i) = 0.0d0
                BigU_ghost(4, i) = 0.0d0
                BigU_ghost(5, i) = P0 / (gamma - 1) + 0.5d0 * r0 * u_in*u_in

            elseif (face%ftype(i) == 3) then
                ! Outlet: zero-gradient
                BigU_ghost(:,i)  = Ucl(:)

            elseif (face%ftype(i) == 4) then
                ! No-slip adiabatic wall: reverse the full velocity vector.
                BigU_ghost(1, i) =  r
                BigU_ghost(2, i) = -Ucl(2)
                BigU_ghost(3, i) = -Ucl(3)
                BigU_ghost(4, i) = -Ucl(4)
                BigU_ghost(5, i) =  E
            end if
        end do
    end subroutine set_bc_ghost3d

    !----------------------------------------------------------------
    ! 3D counterpart of setup_implicit_bc (Flux2D.f90): boundary
    ! reflection matrices E_mat = d(BigU_ghost)/d(BigU_CL), one 5x5
    ! block per boundary face. Same BC-type dispatch as the ghost-state
    ! builder above -- confirmed (Phase 3 Session 3 derivation) that no
    ! BC type needs direction-specific handling beyond the extra nz
    ! component: wall/symmetry is the reflection I - 2 n(x)n restricted
    ! to the (u,v,w) momentum block, inlet is zero (prescribed), outlet
    ! is identity (zero-gradient), no-slip is diag(1,-1,-1,-1,1).
    !----------------------------------------------------------------
    subroutine setup_implicit_bc3d(ugrid, face, E_mat)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        real(8), intent(inout)      :: E_mat(ne3d, ne3d, ugrid%nff)
        integer                     :: i, nif, nff, j
        real(8)                     :: nx, ny, nz

        nff  = ugrid%nff
        nif = ugrid%nif

        do i = nif+1, nff
            nx = face%nx(i);  ny = face%ny(i);  nz = face%nz(i)

            if (face%ftype(i) == 1) then
                ! Wall / symmetry: reflect the full (u,v,w) block.
                E_mat(:,:,i) = 0.0d0
                E_mat(1,1,i) = 1.0d0
                E_mat(2,2,i) = 1.0d0 - 2.0d0*nx*nx
                E_mat(2,3,i) = -2.0d0*nx*ny
                E_mat(2,4,i) = -2.0d0*nx*nz
                E_mat(3,2,i) = -2.0d0*ny*nx
                E_mat(3,3,i) = 1.0d0 - 2.0d0*ny*ny
                E_mat(3,4,i) = -2.0d0*ny*nz
                E_mat(4,2,i) = -2.0d0*nz*nx
                E_mat(4,3,i) = -2.0d0*nz*ny
                E_mat(4,4,i) = 1.0d0 - 2.0d0*nz*nz
                E_mat(5,5,i) = 1.0d0
            elseif (face%ftype(i) == 2) then
                ! Inlet: prescribed values -> zero local matrix
                E_mat(:,:,i) = 0.0d0
            elseif (face%ftype(i) == 3) then
                ! Outlet: zero-gradient -> identity
                E_mat(:,:,i) = 0.0d0
                do j = 1, ne3d
                    E_mat(j,j,i) = 1.0d0
                end do
            elseif (face%ftype(i) == 4) then
                ! No-slip: ghost = (rho, -rho*u, -rho*v, -rho*w, E)
                E_mat(:,:,i) = 0.0d0
                E_mat(1,1,i) =  1.0d0
                E_mat(2,2,i) = -1.0d0
                E_mat(3,3,i) = -1.0d0
                E_mat(4,4,i) = -1.0d0
                E_mat(5,5,i) =  1.0d0
            end if
        end do
    end subroutine setup_implicit_bc3d

    !----------------------------------------------------------------
    ! 3D extension of SWJacobians (Flux2D.f90): closed-form compact
    ! S^-1 C^-1 Lambda C S per Candler eq. (23), with w and nz restored.
    ! See Phase 3 Session 2 derivation: term-by-term identical to the 2D
    ! routine with u,v,nx,ny -> u,v,w,nx,ny,nz.
    !----------------------------------------------------------------
    subroutine SWJacobians3d(lam, lh, lt, u, v, w, c, ho, gamma, A, nx, ny, nz)
        implicit none
        real(8), intent(in)  :: lam, lh, lt, u, v, w, c, ho, gamma
        real(8), intent(in)  :: nx, ny, nz
        real(8), intent(out) :: A(ne3d,ne3d)
        real(8) :: un
        real(8) :: term1l(ne3d,1), term1r(1,ne3d)
        real(8) :: term2l(ne3d,1), term2r(1,ne3d), id(ne3d,ne3d)
        integer :: i

        un = u*nx + v*ny + w*nz

        term1l(1,1) = lh / c**2
        term1l(2,1) = (u * lh + c * nx * lt) / c**2
        term1l(3,1) = (v * lh + c * ny * lt) / c**2
        term1l(4,1) = (w * lh + c * nz * lt) / c**2
        term1l(5,1) = (ho * lh + un * c * lt) / c**2

        term1r(1,1) = (gamma - 1.0d0) * (0.5d0 * (u**2 + v**2 + w**2))
        term1r(1,2) = -u * (gamma - 1.0d0)
        term1r(1,3) = -v * (gamma - 1.0d0)
        term1r(1,4) = -w * (gamma - 1.0d0)
        term1r(1,5) = (gamma - 1.0d0)

        term2l(1,1) = lt / c
        term2l(2,1) = u * lt / c + nx * lh
        term2l(3,1) = v * lt / c + ny * lh
        term2l(4,1) = w * lt / c + nz * lh
        term2l(5,1) = ho * lt / c + un * lh

        term2r(1,1) = -un
        term2r(1,2) = nx
        term2r(1,3) = ny
        term2r(1,4) = nz
        term2r(1,5) = 0.0d0

        id = 0.0d0
        do i = 1, ne3d
            id(i,i) = 1.0d0
        end do

        A(:,:) = matmul(term1l, term1r) + matmul(term2l, term2r) + lam * id(:,:)

    end subroutine SWJacobians3d

    !----------------------------------------------------------------
    ! Exact Jacobian of the inviscid slip-wall flux F_wall = (0, p*nx,
    ! p*ny, p*nz, p*un), 3D extension of wall_flux_jacobian (Flux2D.f90).
    !----------------------------------------------------------------
    subroutine wall_flux_jacobian3d(r, u, v, w, p, un, nx, ny, nz, gamma, A)
        implicit none
        real(8), intent(in)  :: r, u, v, w, p, un, nx, ny, nz, gamma
        real(8), intent(out) :: A(ne3d,ne3d)
        real(8) :: dPdU(ne3d), dundU(ne3d)

        dPdU(1) = (gamma - 1.0d0) * 0.5d0 * (u*u + v*v + w*w)
        dPdU(2) = -(gamma - 1.0d0) * u
        dPdU(3) = -(gamma - 1.0d0) * v
        dPdU(4) = -(gamma - 1.0d0) * w
        dPdU(5) =  (gamma - 1.0d0)

        dundU(1) = -un / r
        dundU(2) =  nx / r
        dundU(3) =  ny / r
        dundU(4) =  nz / r
        dundU(5) =  0.0d0

        A(1,:) = 0.0d0
        A(2,:) = nx * dPdU(:)
        A(3,:) = ny * dPdU(:)
        A(4,:) = nz * dPdU(:)
        A(5,:) = un * dPdU(:) + p * dundU(:)
    end subroutine wall_flux_jacobian3d

    ! Array-level conserved -> primitive conversion, 3D counterpart of
    ! cons2prim (Flux2D.f90), extended with w-momentum.
    subroutine cons2prim3d(BigU, gamma, ugrid, r, u, v, w, velmag, E, p, c, ho)
        implicit none
        type(grid_t), intent(in) :: ugrid
        real(8), intent(in)  :: BigU(ne3d,ugrid%nel), gamma
        real(8), intent(out) :: r(ugrid%nel), u(ugrid%nel), v(ugrid%nel), w(ugrid%nel)
        real(8), intent(out) :: velmag(ugrid%nel), E(ugrid%nel), p(ugrid%nel), c(ugrid%nel), ho(ugrid%nel)
        integer :: i, nel

        nel = ugrid%nel

        do i = 1, nel
            r(i) = BigU(1,i)
            u(i) = BigU(2,i) / r(i)
            v(i) = BigU(3,i) / r(i)
            w(i) = BigU(4,i) / r(i)
            velmag(i) = sqrt(u(i)**2 + v(i)**2 + w(i)**2)
            E(i) = BigU(5,i)
            p(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma * p(i) / r(i))
            ho(i) = (E(i) + p(i)) / r(i)
        end do
    end subroutine cons2prim3d

    ! BigU = (rho, rho*u, rho*v, rho*w, E)  ->  W = (rho, u, v, w, p)
    subroutine cons_to_prim_single3d(BigU, gamma, W)
        implicit none
        real(8), intent(in)  :: BigU(ne3d), gamma
        real(8), intent(out) :: W(ne3d)
        real(8) :: r, u, v, w_, E, velmag2

        r = BigU(1)
        u = BigU(2) / r
        v = BigU(3) / r
        w_ = BigU(4) / r
        E = BigU(5)
        velmag2 = u*u + v*v + w_*w_

        W(1) = r
        W(2) = u
        W(3) = v
        W(4) = w_
        W(5) = (gamma - 1.0d0) * (E - 0.5d0 * r * velmag2)
    end subroutine cons_to_prim_single3d

    ! W = (rho, u, v, w, p)  ->  U = (rho, rho*u, rho*v, rho*w, E)
    subroutine prim2cons3d(W, U_out, gam)
        implicit none
        real(8), intent(in)  :: W(ne3d), gam
        real(8), intent(out) :: U_out(ne3d)
        U_out(1) = W(1)
        U_out(2) = W(1) * W(2)
        U_out(3) = W(1) * W(3)
        U_out(4) = W(1) * W(4)
        U_out(5) = W(5) / (gam - 1.0d0) + 0.5d0*W(1)*(W(2)**2 + W(3)**2 + W(4)**2)
    end subroutine prim2cons3d

    !----------------------------------------------------------------
    ! Single loop over all nff faces: given already-reconstructed
    ! conserved left/right states UL, UR (boundary faces: UR already the
    ! BC ghost, per the caller -- see recon_muscl3d), compute the 3D MSW
    ! numerical flux via the eigensystem above. Mirrors the flux-loop half
    ! of MSW1_MUSCL (Flux2D.f90), extended to 5 equations / 3D normals.
    !
    ! MODIFIED Steger-Warming (the "M" in MSW1): the split Jacobians A+-
    ! are evaluated at states blended toward the face average with the
    ! pressure-gradient weight wt = 1/(1 + pgrad^2), exactly as the 2D
    ! MSW1 (Flux2D.f90) does. In smooth flow (wt -> 1) both Jacobians see
    ! the SAME average state, so the flux is nearly central -- this is
    ! what keeps Steger-Warming's shear-layer dissipation under control;
    ! across a shock (wt -> 0) it reverts to the fully one-sided split.
    ! The 3D port originally omitted this blending (plain first-order SW),
    ! which over-diffused wall boundary layers and inflated the flat-plate
    ! skin friction by ~50% relative to the validated 2D solver on the
    ! SAME grid (Phase 3 follow-up investigation).
    !----------------------------------------------------------------
    subroutine MSW1_flux3d(UL, UR, gamma, ugrid, face, flux, Ap, Am, eps0_in)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        real(8), intent(in)         :: UL(ne3d, ugrid%nff), UR(ne3d, ugrid%nff), gamma
        real(8), intent(in), optional :: eps0_in
        real(8), intent(out)        :: flux(ne3d, ugrid%nff), Ap(ne3d,ne3d,ugrid%nff), Am(ne3d,ne3d,ugrid%nff)

        real(8) :: W_L(ne3d), W_R(ne3d), Ubl(ne3d), Ubr(ne3d)
        real(8) :: eps0, lam, lp, lm, lt, lh, nx, ny, nz, unL, unR
        real(8) :: pgrad, wt
        integer :: i, nff

        nff = ugrid%nff
        eps0 = 0.30d0
        if (present(eps0_in)) eps0 = eps0_in

        do i = 1, nff
            nx = face%nx(i);  ny = face%ny(i);  nz = face%nz(i)

            ! Pressure-gradient blending weight from the unblended states
            call cons_to_prim_single3d(UL(:,i), gamma, W_L)
            call cons_to_prim_single3d(UR(:,i), gamma, W_R)
            pgrad = (W_R(5) - W_L(5)) / min(W_R(5), W_L(5))
            wt = 1.0d0 / (1.0d0 + pgrad*pgrad)
            Ubl(:) = 0.5d0*wt*(UL(:,i) + UR(:,i)) + (1.0d0 - wt)*UL(:,i)
            Ubr(:) = 0.5d0*wt*(UL(:,i) + UR(:,i)) + (1.0d0 - wt)*UR(:,i)

            ! --- Left (blended) state -> A+ ---
            call cons_to_prim_single3d(Ubl, gamma, W_L)
            unL = W_L(2)*nx + W_L(3)*ny + W_L(4)*nz
            call compute_eigenvalues(unL, W_L(5), W_L(1), gamma, eps0, lam, lp, lm)
            lt = 0.5d0 * (lp - lm)
            lh = 0.5d0 * (lp + lm - 2.0d0 * lam)
            call SWJacobians3d(lam, lh, lt, W_L(2), W_L(3), W_L(4), sqrt(gamma*W_L(5)/W_L(1)), &
                                (Ubl(5) + W_L(5))/W_L(1), gamma, Ap(:,:,i), nx, ny, nz)

            ! --- Right (blended) state -> A- ---
            call cons_to_prim_single3d(Ubr, gamma, W_R)
            unR = W_R(2)*nx + W_R(3)*ny + W_R(4)*nz
            call compute_eigenvalues_neg(unR, W_R(5), W_R(1), gamma, eps0, lam, lp, lm)
            lt = 0.5d0 * (lp - lm)
            lh = 0.5d0 * (lp + lm - 2.0d0 * lam)
            call SWJacobians3d(lam, lh, lt, W_R(2), W_R(3), W_R(4), sqrt(gamma*W_R(5)/W_R(1)), &
                                (Ubr(5) + W_R(5))/W_R(1), gamma, Am(:,:,i), nx, ny, nz)

            ! Flux uses the UNblended states (Jacobians carry the blend),
            ! same as 2D MSW1.
            flux(:,i) = (matmul(Ap(:,:,i), UL(:,i)) + matmul(Am(:,:,i), UR(:,i))) * face%ss(i)

            ! Walls, slip (1, incl. the k=1/Nz+1 symmetry faces) or no-slip
            ! (4): inviscid flux reduces to the pure pressure flux.
            if (face%ftype(i) == 1 .or. face%ftype(i) == 4) then
                flux(1,i) = 0.0d0
                flux(2,i) = W_L(5)*nx*face%ss(i)
                flux(3,i) = W_L(5)*ny*face%ss(i)
                flux(4,i) = W_L(5)*nz*face%ss(i)
                flux(5,i) = W_L(5)*(W_L(2)*nx + W_L(3)*ny + W_L(4)*nz)*face%ss(i)

                call wall_flux_jacobian3d(W_L(1), W_L(2), W_L(3), W_L(4), W_L(5), &
                                          W_L(2)*nx + W_L(3)*ny + W_L(4)*nz, nx, ny, nz, gamma, Ap(:,:,i))
                Am(:,:,i) = 0.0d0
            end if
        end do

    end subroutine MSW1_flux3d

end module flux_inviscid_3d
