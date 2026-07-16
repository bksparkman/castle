module recon_muscl3d
    ! MUSCL reconstruction for the 3D flux, built on the 3D
    ! weighted-least-squares gradient (grad_lsq3d), mirroring the 2D
    ! recon_muscl module exactly (Phase 3 Session 4 rewrite).
    !
    ! History: Session 2 originally built this on a direction-explicit
    ! per-face-family ihop/CLL-CRR 4-point (kappa=-1) stencil instead --
    ! a deliberate stand-in ("which formulation a '1' [ihop] actually
    ! selects is not decided yet", grid_io.f90). That scheme was only
    ! ever exercised by piecewise-constant Sod-type checks, where the
    ! reconstruction slope is structurally zero at the (cell-aligned)
    ! discontinuity regardless of scheme -- so its behavior on genuinely
    ! smooth, multi-directional data was untested until Session 4's 3D
    ! Taylor-Green regression, which measured its numerical KE dissipation
    ! at ~4-5x an equivalent WLSQ/central scheme at matched resolution.
    ! Replacing it with the same WLSQ-gradient architecture as 2D (instead
    ! of just retuning kappa) removes that gap at the source instead of
    ! papering over it. face%ihop/build_ihop3d are left in grid_io.f90
    ! (unused by this module now) since removing them is a separate,
    ! larger cleanup out of this session's scope.
    !
    ! Reconstruction is done in primitive variables W = (rho,u,v,w,p) for
    ! the same reason as the 2D version: component-wise limiting of
    ! conserved variables does not guarantee p > 0 near shocks.
    use grid_io
    use flux_inviscid_3d, only: ne3d, cons_to_prim_single3d, prim2cons3d
    use grad_lsq3d
    use recon_muscl, only: limiter
    implicit none

    contains

    subroutine MUSCL_reconstruct_3d(BigU, BigU_ghost, ugrid, face, fconn, lsq, UL, UR, &
                                     limiter_type, muscl_order)
        implicit none
        type(grid_t),      intent(in) :: ugrid
        type(face_t),       intent(in) :: face
        type(face_conn_t),  intent(in) :: fconn
        type(grad_work3d_t), intent(in) :: lsq
        real(8), intent(in)  :: BigU(ne3d, ugrid%nel)
        real(8), intent(in)  :: BigU_ghost(ne3d, ugrid%nff)
        real(8), intent(out) :: UL(ne3d, ugrid%nff), UR(ne3d, ugrid%nff)
        integer, intent(in)  :: limiter_type
        integer, intent(in)  :: muscl_order

        integer :: i, k, CL, CR, nel
        real(8) :: deltaL(ne3d), deltaR(ne3d), delta_face(ne3d)
        real(8) :: phi_L(ne3d), phi_R(ne3d), rr
        real(8) :: dxf, dyf, dzf
        real(8) :: WL(ne3d), WR(ne3d)
        real(8) :: W(ne3d, ugrid%nel)
        real(8), allocatable :: gradW(:,:,:)   ! (ngdim3, nel, ne3d)

        real(8), parameter :: gamma_loc = 1.4d0
        real(8), parameter :: rho_floor = 1.0d-8
        real(8), parameter :: P_floor   = 1.0d-8
        real(8), parameter :: eps       = 1.0d-14

        nel = ugrid%nel

        do i = 1, nel
            call cons_to_prim_single3d(BigU(:,i), gamma_loc, W(:,i))
        end do

        !==============================================================
        ! Cell gradients of each primitive variable (2nd order only)
        !==============================================================
        if (muscl_order >= 2) then
            allocate(gradW(ngdim3, nel, ne3d))
            do k = 1, ne3d
                call lsq_grad_scalar3d(ugrid, face, fconn, lsq, W(k,:), gradW(:,:,k))
            end do
        end if

        !==============================================================
        ! Single face loop (WLSQ gradients need no per-family split --
        ! that was an ihop-stencil requirement, not a WLSQ one).
        !==============================================================
        do i = 1, ugrid%nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            !-------------------------------------------------------
            ! First order, or boundary face: UR is the BC ghost.
            !-------------------------------------------------------
            if (muscl_order == 1 .or. face%ftype(i) /= 0 .or. CR < 1) then
                call prim2cons3d(W(:,CL), UL(:,i), gamma_loc)
                if (face%ftype(i) == 0) then
                    call prim2cons3d(W(:,CR), UR(:,i), gamma_loc)
                else
                    UR(:,i) = BigU_ghost(:,i)
                end if
                cycle
            end if

            !-------------------------------------------------------
            ! Interior, second order: gradient-based MUSCL in W-space,
            ! same "virtual upwind difference" construction as 2D's
            ! MUSCL_reconstruct (Darwish & Moukalled).
            !-------------------------------------------------------
            dxf = ugrid%xce(1,CR) - ugrid%xce(1,CL)
            dyf = ugrid%xce(2,CR) - ugrid%xce(2,CL)
            dzf = ugrid%xce(3,CR) - ugrid%xce(3,CL)

            delta_face(:) = W(:,CR) - W(:,CL)
            do k = 1, ne3d
                deltaL(k) = 2.0d0*(gradW(1,CL,k)*dxf + gradW(2,CL,k)*dyf + gradW(3,CL,k)*dzf) &
                            - delta_face(k)
                deltaR(k) = 2.0d0*(gradW(1,CR,k)*dxf + gradW(2,CR,k)*dyf + gradW(3,CR,k)*dzf) &
                            - delta_face(k)
            end do

            do k = 1, ne3d
                if (abs(deltaL(k)) > eps) then
                    rr = delta_face(k) / deltaL(k)
                    call limiter(rr, phi_L(k), limiter_type)
                else
                    phi_L(k) = 0.0d0
                end if
                if (abs(deltaR(k)) > eps) then
                    rr = delta_face(k) / deltaR(k)
                    call limiter(rr, phi_R(k), limiter_type)
                else
                    phi_R(k) = 0.0d0
                end if
            end do

            WL(:) = W(:,CL) + 0.5d0 * phi_L(:) * deltaL(:)
            WR(:) = W(:,CR) - 0.5d0 * phi_R(:) * deltaR(:)

            WL(1) = max(WL(1), rho_floor)
            WL(5) = max(WL(5), P_floor)
            WR(1) = max(WR(1), rho_floor)
            WR(5) = max(WR(5), P_floor)

            call prim2cons3d(WL, UL(:,i), gamma_loc)
            call prim2cons3d(WR, UR(:,i), gamma_loc)

        end do

        if (allocated(gradW)) deallocate(gradW)

    end subroutine MUSCL_reconstruct_3d

end module recon_muscl3d
