module MUSCL_reconstruction
    use makegrid
    implicit none
    
contains

    !===============================================================
    ! MUSCL reconstruction for all faces.
    !
    ! Reconstruction is performed in PRIMITIVE variable space
    ! W = [rho, u, v, P] with the kappa=0 (0.5-factor) scheme.
    !
    ! Why primitive variables?
    ! Component-wise limiting of conserved variables [rho,rhou,rhov,E]
    ! does NOT guarantee positive pressure: the limiters can individually
    ! bound each component while their combination gives
    ! P = (gamma-1)*(E - 0.5*rho*V^2) < 0 near shocks.
    ! Limiting P directly as a primitive prevents this completely.
    !
    ! The Ug argument is retained for interface compatibility; it is used
    ! only for the degenerate CRR > nc case (never reached on normal grids).
    !===============================================================
    subroutine MUSCL_reconstruct(U, Ug, ugrid, face, fconn, fneigh, UL, UR, &
                                  limiter_type, muscl_order)
        implicit none
        type(UGridType), intent(in)     :: ugrid
        type(FaceType),  intent(in)     :: face
        type(FaceConn),  intent(in)     :: fconn
        type(FaceNeighbors), intent(in) :: fneigh
        real(8), intent(in)  :: U(4, ugrid%nc)
        real(8), intent(in)  :: Ug(4, ugrid%nf)
        real(8), intent(out) :: UL(4, ugrid%nf), UR(4, ugrid%nf)
        integer, intent(in)  :: limiter_type
        integer, intent(in)  :: muscl_order
        
        integer  :: i, k, CL, CR, CLL, CRR, nc
        real(8)  :: deltaL(4), deltaR(4), delta_face(4)
        real(8)  :: phi_L(4), phi_R(4), r_ratio(4)
        real(8)  :: eps

        ! Primitive variable arrays  W = [rho, u, v, P]
        real(8)  :: W(4, ugrid%nc)
        real(8)  :: W_CL(4), W_CR(4), W_CLL(4), W_CRR(4), WL(4), WR(4)

        real(8), parameter :: gamma_loc = 1.4d0
        real(8), parameter :: rho_floor = 1.0d-8
        real(8), parameter :: P_floor   = 1.0d-8

        eps = 1.0d-14
        nc  = ugrid%nc

        !==============================================================
        ! Convert ALL cells to primitives W = [rho, u, v, P].
        ! Limiting in W-space guarantees WL(4)=P_L >= P_floor > 0,
        ! eliminating the "P < 0 → sqrt(-) → NaN" blow-up.
        !==============================================================
        do i = 1, nc
            W(1,i) = U(1,i)
            if (U(1,i) > rho_floor) then
                W(2,i) = U(2,i) / U(1,i)
                W(3,i) = U(3,i) / U(1,i)
            else
                W(2,i) = 0.0d0
                W(3,i) = 0.0d0
            end if
            W(4,i) = (gamma_loc - 1.0d0) * &
                     (U(4,i) - 0.5d0*U(1,i)*(W(2,i)**2 + W(3,i)**2))
            W(4,i) = max(W(4,i), P_floor)
        end do

        !==============================================================
        ! Main face loop
        !==============================================================
        do i = 1, ugrid%nf
            CL  = fneigh%CL(i)
            CR  = fneigh%CR(i)
            CLL = fneigh%CLL(i)
            CRR = fneigh%CRR(i)

            !-----------------------------------------------------------
            ! FIRST-ORDER
            !-----------------------------------------------------------
            if (muscl_order == 1) then
                if (face%ftype(i) == 0) then
                    call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                    call prim2cons(W(:,CR), UR(:,i), gamma_loc)
                else
                    call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                    UR(:,i) = Ug(:,i)
                end if
                cycle
            end if

            !-----------------------------------------------------------
            ! BOUNDARY FACE: first-order (UR will be overwritten by BC)
            !-----------------------------------------------------------
            if (face%ftype(i) /= 0 .or. CR < 1) then
                call prim2cons(W(:,CL), UL(:,i), gamma_loc)
                UR(:,i) = Ug(:,i)
                cycle
            end if

            !-----------------------------------------------------------
            ! INTERIOR SECOND-ORDER: kappa=0 MUSCL in primitive space
            !-----------------------------------------------------------
            W_CL = W(:,CL)
            W_CR = W(:,CR)

            ! Second neighbors — fall back to zero slope at domain edges
            if (CLL > 0 .and. CLL <= nc) then
                W_CLL = W(:,CLL)
            else
                W_CLL = W_CL       ! deltaL = 0  →  phi_L = 0  →  1st-order
            end if

            if (CRR > 0 .and. CRR <= nc) then
                W_CRR = W(:,CRR)
            else
                W_CRR = W_CR       ! deltaR = 0  →  phi_R = 0  →  1st-order
            end if

            deltaL(:)    = W_CL(:) - W_CLL(:)   ! upwind slope at CL
            deltaR(:)    = W_CRR(:) - W_CR(:)   ! downwind slope at CR
            delta_face(:)= W_CR(:) - W_CL(:)    ! face-centred jump

            ! Separate limiters for each side
            do k = 1, 4
                if (abs(delta_face(k)) > eps) then
                    r_ratio(k) = deltaL(k) / delta_face(k)
                    call limiter(r_ratio(k), phi_L(k), limiter_type)
                    r_ratio(k) = deltaR(k) / delta_face(k)
                    call limiter(r_ratio(k), phi_R(k), limiter_type)
                else
                    phi_L(k) = 0.0d0
                    phi_R(k) = 0.0d0
                end if
            end do

            ! kappa = 0 reconstruction (0.5-factor, van Leer style)
            WL(:) = W_CL(:) + 0.5d0 * phi_L(:) * deltaL(:)
            WR(:) = W_CR(:) - 0.5d0 * phi_R(:) * deltaR(:)

            ! Clamp: pressure is bounded below by P_floor by construction
            WL(1) = max(WL(1), rho_floor)
            WL(4) = max(WL(4), P_floor)
            WR(1) = max(WR(1), rho_floor)
            WR(4) = max(WR(4), P_floor)

            call prim2cons(WL, UL(:,i), gamma_loc)
            call prim2cons(WR, UR(:,i), gamma_loc)

        end do

    end subroutine MUSCL_reconstruct

    !===============================================================
    ! Convert primitive W=[rho,u,v,P] -> conserved U=[rho,rhou,rhov,E]
    !===============================================================
    subroutine prim2cons(W, U_out, gam)
        implicit none
        real(8), intent(in)  :: W(4), gam
        real(8), intent(out) :: U_out(4)
        U_out(1) = W(1)
        U_out(2) = W(1) * W(2)
        U_out(3) = W(1) * W(3)
        U_out(4) = W(4) / (gam - 1.0d0) + 0.5d0*W(1)*(W(2)**2 + W(3)**2)
    end subroutine prim2cons

    !===============================================================
    ! enforce_physical_bounds kept as belt-and-suspenders guard
    !===============================================================
    subroutine enforce_physical_bounds(U_recon, U_cell, rho_min, P_min)
        implicit none
        real(8), intent(inout) :: U_recon(4)
        real(8), intent(in)    :: U_cell(4)
        real(8), intent(out)   :: rho_min, P_min
        real(8) :: rho, u, v, E, P
        real(8), parameter :: gamma = 1.4d0
        real(8), parameter :: thresh = 1.0d-10

        rho     = U_recon(1)
        rho_min = rho
        P_min   = 0.0d0

        if (rho < thresh) then
            U_recon(:) = U_cell(:);  return
        end if
        u = U_recon(2)/rho;  v = U_recon(3)/rho;  E = U_recon(4)
        P = (gamma-1.0d0)*(E - 0.5d0*rho*(u*u+v*v))
        P_min = P
        if (P < thresh) U_recon(:) = U_cell(:)

    end subroutine enforce_physical_bounds

    !===============================================================
    ! Limiter (subroutine form, as in original)
    !===============================================================
    subroutine limiter(r, phi, limiter_type)
        implicit none
        real(8), intent(in)  :: r
        integer, intent(in)  :: limiter_type
        real(8), intent(out) :: phi

        select case(limiter_type)
            case(0);  phi = 1.0d0
            case(1);  phi = max(0.0d0, min(1.0d0, r))         ! Minmod
            case(2);  phi = (r + abs(r)) / (1.0d0 + abs(r))   ! Van Leer
            case(3);  phi = max(0.0d0, min(2.0d0*r, 1.0d0), min(r, 2.0d0))  ! Superbee
            case(4);  phi = (r*r + r) / (r*r + 1.0d0)         ! Van Albada
            case default; phi = 1.0d0
        end select

    end subroutine limiter

end module MUSCL_reconstruction
