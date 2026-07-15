module recon_muscl3d
    ! Direction-explicit MUSCL reconstruction for the 3D flux (Phase 3
    ! Session 2). Architecture (locked in for Phase 4/5, per session
    ! prompt): three loops, one per face family (face%idir == 1/2/3),
    ! each pulling the LOCAL 1D stencil in that direction from the
    ! structured connectivity built in Session 1 -- fconn%CL/CR for the
    ! immediate neighbors, face%ihop for the second neighbor (CLL/CRR) --
    ! rather than a general unstructured gradient (that's what face%ihop
    ! was built for; see its docstring in grid_io.f90). This is a
    ! DIFFERENT algorithm from the 2D recon_muscl's WLSQ-gradient scheme:
    ! it's the classic 4-point (CLL,CL,CR,CRR) slope-ratio MUSCL the WLSQ
    ! version replaced for 2D, resurrected here per-face via ihop instead
    ! of the old dead per-cell CLL/CRR arrays.
    !
    ! Reconstruction is done in primitive variables W = (rho,u,v,w,p) for
    ! the same reason as the 2D version: component-wise limiting of
    ! conserved variables does not guarantee p > 0 near shocks.
    use grid_io
    use flux_inviscid_3d, only: ne3d, cons_to_prim_single3d, prim2cons3d
    use recon_muscl, only: limiter
    implicit none

    contains

    subroutine MUSCL_reconstruct_3d(BigU, BigU_ghost, ugrid, face, fconn, UL, UR, &
                                     limiter_type, muscl_order)
        implicit none
        type(grid_t),      intent(in) :: ugrid
        type(face_t),       intent(in) :: face
        type(face_conn_t),  intent(in) :: fconn
        real(8), intent(in)  :: BigU(ne3d, ugrid%nel)
        real(8), intent(in)  :: BigU_ghost(ne3d, ugrid%nff)
        real(8), intent(out) :: UL(ne3d, ugrid%nff), UR(ne3d, ugrid%nff)
        integer, intent(in)  :: limiter_type
        integer, intent(in)  :: muscl_order

        integer :: i, k, CL, CR, CLL, CRR, nel, fam
        real(8) :: deltaL(ne3d), deltaR(ne3d), delta_face(ne3d)
        real(8) :: phi_L(ne3d), phi_R(ne3d), rr
        real(8) :: WL(ne3d), WR(ne3d), WCLL(ne3d), WCRR(ne3d)
        real(8) :: W(ne3d, ugrid%nel)

        real(8), parameter :: gamma_loc = 1.4d0
        real(8), parameter :: rho_floor = 1.0d-8
        real(8), parameter :: P_floor   = 1.0d-8
        real(8), parameter :: eps       = 1.0d-14

        nel = ugrid%nel

        do i = 1, nel
            call cons_to_prim_single3d(BigU(:,i), gamma_loc, W(:,i))
        end do

        !==============================================================
        ! Three direction-explicit loops, filtered by face family.
        !==============================================================
        do fam = 1, 3
            do i = 1, ugrid%nff
                if (face%idir(i) /= fam) cycle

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
                ! Interior, second order: classic 4-point (CLL,CL,CR,CRR)
                ! MUSCL, with CLL/CRR from face%ihop. A missing hop
                ! (domain boundary one cell further out) falls back to a
                ! zero upwind difference -> phi = 0 -> first order on
                ! that side only.
                !-------------------------------------------------------
                if (face%ihop(1,1,i) == 1) then
                    CLL = face%ihop(2,1,i)
                    WCLL(:) = W(:,CLL)
                else
                    WCLL(:) = W(:,CL)
                end if
                if (face%ihop(1,2,i) == 1) then
                    CRR = face%ihop(2,2,i)
                    WCRR(:) = W(:,CRR)
                else
                    WCRR(:) = W(:,CR)
                end if

                delta_face(:) = W(:,CR) - W(:,CL)
                deltaL(:)     = W(:,CL) - WCLL(:)
                deltaR(:)     = WCRR(:) - W(:,CR)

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
        end do

    end subroutine MUSCL_reconstruct_3d

end module recon_muscl3d
