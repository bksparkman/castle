module recon_muscl
    use mesh_types
    use grad_lsq
    implicit none

contains

    !===============================================================
    ! MUSCL reconstruction for all faces, built on the Stage 5
    ! weighted-least-squares gradient operator (gradient_lsq).
    !
    ! Reconstruction is performed in PRIMITIVE variable space
    ! W = [rho, u, v, P].
    !
    ! Why primitive variables?
    ! Component-wise limiting of conserved variables [rho,rhou,rhov,E]
    ! does NOT guarantee positive pressure: the limiters can individually
    ! bound each component while their combination gives
    ! P = (gamma-1)*(E - 0.5*rho*V^2) < 0 near shocks.
    ! Limiting P directly as a primitive prevents this completely.
    !
    ! Slopes come from the cell-centered WLSQ gradient instead of the
    ! old CLL/CRR second-neighbor stencil. For face f between CL and CR
    ! with centroid offset d = xce(CR) - xce(CL):
    !
    !     delta_face = W_CR - W_CL                    (face jump)
    !     deltaL     = 2*(grad W_CL . d) - delta_face (virtual upwind
    !                                                  difference at CL)
    !     deltaR     = 2*(grad W_CR . d) - delta_face (virtual downwind
    !                                                  difference at CR)
    !
    ! i.e. deltaL is the difference W_CL - W_upwind where W_upwind is
    ! the gradient's linear extrapolation one stencil step behind CL
    ! (Darwish & Moukalled, "TVD schemes for unstructured grids").
    ! On a uniform 1D line the central gradient gives exactly
    ! deltaL = W_CL - W_CLL and deltaR = W_CRR - W_CR, so this
    ! reproduces the old stencil there; on curved/stretched grids the
    ! gradient sees all face neighbors, and cells next to boundaries
    ! keep a genuine (one-sided) slope instead of the old zero-slope
    ! fallback when CLL/CRR did not exist.
    !
    ! The limited reconstruction is then, per component,
    !     WL = W_CL + 0.5*phi(rL)*deltaL,  rL = delta_face/deltaL
    !     WR = W_CR - 0.5*phi(rR)*deltaR,  rR = delta_face/deltaR
    ! phi multiplies the UPWIND difference, so the ratio it sees is
    ! downwind/upwind — with that pairing phi(r) <= min(2, 2r) bounds
    ! the correction by both deltaL and delta_face (TVD), and van Leer
    ! reduces to the classic harmonic slope 2*deltaL*delta_face /
    ! (deltaL + delta_face). (The previous code paired phi with the
    ! inverted ratio deltaL/delta_face: near a discontinuity, where
    ! delta_face is small and deltaL large, phi -> 2 and the correction
    ! grew like 2*deltaL — an unbounded extrapolation that drove P < 0
    ! at the Sod diaphragm and the ramp shock foot for the compressive
    ! limiters.) phi(1) = 1 recovers the unlimited second-order
    ! upwind-biased scheme, so lim = 0 is unaffected by the pairing.
    !
    ! The BigU_ghost argument supplies the boundary-face right state (BC ghost);
    ! boundary faces stay first-order on the left side.
    !===============================================================
    subroutine MUSCL_reconstruct(BigU, BigU_ghost, ugrid, face, fconn, lsq, UL, UR, &
                                  limiter_type, muscl_order)
        implicit none
        type(grid_t),   intent(in) :: ugrid
        type(face_t),    intent(in) :: face
        type(face_conn_t),    intent(in) :: fconn
        type(grad_work_t), intent(in) :: lsq
        real(8), intent(in)  :: BigU(ne, ugrid%nel)
        real(8), intent(in)  :: BigU_ghost(ne, ugrid%nff)
        real(8), intent(out) :: UL(ne, ugrid%nff), UR(ne, ugrid%nff)
        integer, intent(in)  :: limiter_type
        integer, intent(in)  :: muscl_order

        integer  :: i, k, CL, CR, nel
        real(8)  :: deltaL(ne), deltaR(ne), delta_face(ne)
        real(8)  :: phi_L(ne), phi_R(ne), rr
        real(8)  :: dxf, dyf
        real(8)  :: eps

        ! Primitive variable arrays  W = [rho, u, v, P]
        real(8)  :: W(ne, ugrid%nel)
        real(8)  :: WL(ne), WR(ne)
        ! Cell-centered WLSQ gradients of each primitive, laid out so
        ! gradW(:,:,k) is the contiguous (ngdim, nel) field of variable k.
        real(8), allocatable :: gradW(:,:,:)

        real(8), parameter :: gamma_loc = 1.4d0
        real(8), parameter :: rho_floor = 1.0d-8
        real(8), parameter :: P_floor   = 1.0d-8

        eps = 1.0d-14
        nel  = ugrid%nel

        !==============================================================
        ! Convert ALL cells to primitives W = [rho, u, v, P].
        ! Limiting in W-space guarantees WL(4)=P_L >= P_floor > 0,
        ! eliminating the "P < 0 -> sqrt(-) -> NaN" blow-up.
        !==============================================================
        do i = 1, nel
            W(1,i) = BigU(1,i)
            if (BigU(1,i) > rho_floor) then
                W(2,i) = BigU(2,i) / BigU(1,i)
                W(3,i) = BigU(3,i) / BigU(1,i)
            else
                W(2,i) = 0.0d0
                W(3,i) = 0.0d0
            end if
            W(4,i) = (gamma_loc - 1.0d0) * &
                     (BigU(4,i) - 0.5d0*BigU(1,i)*(W(2,i)**2 + W(3,i)**2))
            W(4,i) = max(W(4,i), P_floor)
        end do

        !==============================================================
        ! Cell gradients of each primitive variable (2nd order only)
        !==============================================================
        if (muscl_order >= 2) then
            allocate(gradW(ngdim, nel, ne))
            do k = 1, ne
                call lsq_grad_scalar(ugrid, face, fconn, lsq, W(k,:), gradW(:,:,k))
            end do
        end if

        !==============================================================
        ! Main face loop
        !==============================================================
        do i = 1, ugrid%nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            !-----------------------------------------------------------
            ! FIRST-ORDER
            !-----------------------------------------------------------
            if (muscl_order == 1) then
                if (face%ftype(i) == 0) then
                    call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                    call prim2cons(W(:,CR), UR(:,i), gamma_loc)
                else
                    call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                    UR(:,i) = BigU_ghost(:,i)
                end if
                cycle
            end if

            !-----------------------------------------------------------
            ! BOUNDARY FACE: first-order (UR is the BC ghost state)
            !-----------------------------------------------------------
            if (face%ftype(i) /= 0 .or. CR < 1) then
                call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                UR(:,i) = BigU_ghost(:,i)
                cycle
            end if

            !-----------------------------------------------------------
            ! INTERIOR SECOND-ORDER: gradient-based MUSCL in W-space
            !-----------------------------------------------------------
            dxf = ugrid%xce(1,CR) - ugrid%xce(1,CL)
            dyf = ugrid%xce(2,CR) - ugrid%xce(2,CL)

            delta_face(:) = W(:,CR) - W(:,CL)
            do k = 1, ne
                deltaL(k) = 2.0d0*(gradW(1,CL,k)*dxf + gradW(2,CL,k)*dyf) &
                            - delta_face(k)
                deltaR(k) = 2.0d0*(gradW(1,CR,k)*dxf + gradW(2,CR,k)*dyf) &
                            - delta_face(k)
            end do

            ! Separate limiters for each side. r = delta_face/delta
            ! (downwind/upwind) because phi multiplies the upwind
            ! difference; see header comment. Zero upwind difference
            ! means zero correction either way -> phi = 0.
            do k = 1, ne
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

            ! Clamp: keep the reconstructed state physical
            WL(1) = max(WL(1), rho_floor)
            WL(4) = max(WL(4), P_floor)
            WR(1) = max(WR(1), rho_floor)
            WR(4) = max(WR(4), P_floor)

            call prim2cons(WL, UL(:,i), gamma_loc)
            call prim2cons(WR, UR(:,i), gamma_loc)

        end do

        if (allocated(gradW)) deallocate(gradW)

    end subroutine MUSCL_reconstruct

    !===============================================================
    ! Convert primitive W=[rho,u,v,P] -> conserved BigU=[rho,rhou,rhov,E]
    !===============================================================
    subroutine prim2cons(W, U_out, gam)
        implicit none
        real(8), intent(in)  :: W(ne), gam
        real(8), intent(out) :: U_out(ne)
        U_out(1) = W(1)
        U_out(2) = W(1) * W(2)
        U_out(3) = W(1) * W(3)
        U_out(4) = W(4) / (gam - 1.0d0) + 0.5d0*W(1)*(W(2)**2 + W(3)**2)
    end subroutine prim2cons

    !===============================================================
    ! Slope limiters phi(r) (Sweby-diagram form).
    !   0 = none (phi = 1, unlimited second order)
    !   1 = minmod     (most dissipative TVD limiter)
    !   2 = van Leer   (smooth, phi -> 2 as r -> inf)
    !   3 = superbee   (least dissipative / compressive TVD limiter)
    !   4 = van Albada (smooth, phi -> 1 as r -> inf; between
    !                   minmod and van Leer in dissipation)
    ! All return phi = 0 for r <= 0 (local extremum -> first order).
    !===============================================================
    subroutine limiter(r, phi, limiter_type)
        implicit none
        real(8), intent(in)  :: r
        integer, intent(in)  :: limiter_type
        real(8), intent(out) :: phi

        select case(limiter_type)
            case(0);  phi = 1.0d0
            case(1);  phi = max(0.0d0, min(1.0d0, r))                       ! Minmod
            case(2);  phi = (r + abs(r)) / (1.0d0 + abs(r))                 ! Van Leer
            case(3);  phi = max(0.0d0, min(2.0d0*r, 1.0d0), min(r, 2.0d0))  ! Superbee
            case(4);  phi = max(0.0d0, (r*r + r) / (r*r + 1.0d0))           ! Van Albada
            case default; phi = 1.0d0
        end select

    end subroutine limiter

end module recon_muscl
