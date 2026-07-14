!================================================================
! THIN-LAYER NAVIER-STOKES WITH DEBUGGING (fixed)
!================================================================
module visc_fluxes
    use makegrid
    implicit none
    
contains

    subroutine viscFlux(U, ugrid, face, fconn, gamma, Ug, Fv)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, Ug(4, ugrid%nf)
        real(8), intent(out)        :: Fv(4, ugrid%nf)

        integer  :: i, nc, nf, CL, CR, n_interior, n_boundary
        real(8)  :: Prandtl, cp, lambda_v, kappa, mu_face
        real(8)  :: nx, ny, Sf, dn
        real(8)  :: Mxx(4,4), Mxy(4,4), Myx(4,4), Myy(4,4), Mdash(4,4)
        real(8)  :: u_face, v_face, T_face
        real(8)  :: Ucl(4), Ucr(4)
        real(8)  :: rL, uL, vL, velmagL, EL, PL, TL
        real(8)  :: rR, uR, vR, velmagR, ER, PR, TR
        real(8)  :: W_L(4), W_R(4), dW_dn(4)
        real(8)  :: xloc(ugrid%nc), yloc(ugrid%nc), gxc(2)
        real(8), parameter :: R_gas = 287.0d0
        
        ! Diagnostic variables
        real(8) :: max_Fv_mass, max_Fv_xmom, max_Fv_ymom, max_Fv_energy
        real(8) :: max_dW(4), max_mu, min_mu, max_dn, min_dn
        integer :: debug_face
        logical, save :: first_call = .true.   ! persist between calls

        integer :: k
        real(8), parameter :: DN_MIN = 1.0d-12
        real(8), parameter :: T_MIN  = 1.0d-8
        real(8), parameter :: MU_MAX = 1.0d6
        real(8), parameter :: FLUX_MAG_MAX = 1.0d12

        nc = ugrid%nc
        nf = ugrid%nf

        ! Physical constants
        Prandtl = 0.71d0
        cp = 1005.0d0

        ! Initialize
        Fv(:,:) = 0.0d0
        xloc(:) = ugrid%xce(1,:)
        yloc(:) = ugrid%xce(2,:)
        
        ! Diagnostics initialization
        max_Fv_mass = 0.0d0
        max_Fv_xmom = 0.0d0
        max_Fv_ymom = 0.0d0
        max_Fv_energy = 0.0d0
        max_dW = 0.0d0
        max_mu = 0.0d0
        min_mu = 1.0d300
        max_dn = 0.0d0
        min_dn = 1.0d300
        n_interior = 0
        n_boundary = 0
        debug_face = 100  ! change as needed

        !================================================================
        ! Loop over all faces
        !================================================================
        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            Sf = face%Sf(i)

            CL = fconn%CL(i)
            CR = fconn%CR(i)

            ! Basic index sanity check for CL
            if (CL < 1 .or. CL > nc) then
                print '(A,I6,A,I6)', 'viscFlux: BAD CL index at face ', i, ' CL=', CL
                stop 1
            end if
           
            !------------------------------------------------------------
            ! Get left cell state (guard density)
            !------------------------------------------------------------
            Ucl(:) = U(:, CL)
            rL = Ucl(1)
            if (rL <= 0.0d0 .or. .not.(rL == rL)) then
                print '(A,I6,A,ES12.5)', 'viscFlux: invalid rL at face ', i, ' rL=', rL
                stop 1
            end if
            uL = Ucl(2) / rL
            vL = Ucl(3) / rL
            velmagL = sqrt(uL**2 + vL**2)
            EL = Ucl(4)
            PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * velmagL**2)
            TL = PL / (R_gas * rL)

            !------------------------------------------------------------
            ! Get right cell state (interior or boundary)
            !------------------------------------------------------------
            if (face%ftype(i) == 0) then
                ! Interior face
                n_interior = n_interior + 1
                ! Check CR validity
                if (CR < 1 .or. CR > nc) then
                    print '(A,I6,A,I6)', 'viscFlux: BAD CR index at interior face ', i, ' CR=', CR
                    stop 1
                end if
                Ucr(:) = U(:, CR)
                dn = sqrt((xloc(CR) - xloc(CL))**2 + (yloc(CR) - yloc(CL))**2)
                rR = Ucr(1)
                if (rR <= 0.0d0 .or. .not.(rR == rR)) then
                    print '(A,I6,A,ES12.5)', 'viscFlux: invalid rR at face ', i, ' rR=', rR
                    stop 1
                end if
                uR = Ucr(2) / rR
                vR = Ucr(3) / rR
                ER = Ucr(4)
                PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
                TR = PR / (R_gas * rR)
            else
                ! Boundary face
                n_boundary = n_boundary + 1
                ! use ghost state array (caller must ensure Ug allocated properly)
                Ucr(:) = Ug(:, i)
                gxc(1) = 2.0d0 * face%fcx(i) - ugrid%xce(1, CL)
                gxc(2) = 2.0d0 * face%fcy(i) - ugrid%xce(2, CL)
                dn = sqrt((gxc(1) - xloc(CL))**2 + (gxc(2) - yloc(CL))**2)

                ! Critical guard on dn
                if (dn < DN_MIN .or. .not.(dn == dn)) then
                    print '(A,I6,A,ES12.5)', 'viscFlux: tiny/invalid dn at boundary face ', i, ' dn=', dn
                    Fv(:,i) = 0.0d0
                    cycle
                end if

                ! >>> CHANGED: no-slip wall now fires on ftype==1 (your actual
                ! wall id). It was ==10, which never occurs, so walls fell into
                ! the slip-ghost branch -> zero wall shear -> no boundary layer.
                if (face%ftype(i) == 1) then
                    ! No-slip wall: set ghost velocities to enforce zero wall velocity
                    rR = Ucr(1)    ! use ghost density (caller sets sensible ghost density)
                    uR = -uL
                    vR = -vL
                    TR = TL      ! adiabatic wall: mirror temperature
                    PR = rR * R_gas * TR
                    ER = PR / (gamma - 1.0d0) + 0.5d0 * rR * (uR**2 + vR**2)
                else
                    ! other boundary: use ghost state values
                    rR = Ucr(1)
                    if (rR <= 0.0d0 .or. .not.(rR == rR)) then
                        print '(A,I6,A,ES12.5)', 'viscFlux: invalid ghost rR at face ', i, ' rR=', rR
                        stop 1
                    end if
                    uR = Ucr(2) / rR
                    vR = Ucr(3) / rR
                    ER = Ucr(4)
                    PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
                    TR = PR / (R_gas * rR)
                end if
            end if

            ! Track min/max dn
            max_dn = max(max_dn, dn)
            min_dn = min(min_dn, dn)

            !------------------------------------------------------------
            ! Average properties at face for M' matrix
            !------------------------------------------------------------
            u_face = 0.5d0 * (uL + uR)
            v_face = 0.5d0 * (vL + vR)
            T_face = 0.5d0 * (TL + TR)

            if (T_face < T_MIN .or. .not.(T_face == T_face)) then
                print '(A,I6,A,ES12.5)', 'viscFlux: tiny/invalid T_face at face ', i, ' T_face=', T_face
                Fv(:,i) = 0.0d0
                cycle
            end if

            ! Sutherland's law
            call sutherland(T_face, mu_face)

            max_mu = max(max_mu, mu_face)
            min_mu = min(min_mu, mu_face)

            if (mu_face <= 0.0d0 .or. .not.(mu_face == mu_face)) then
                print '(A,I6,A,ES12.5)', 'viscFlux: invalid mu at face ', i, ' mu=', mu_face
                stop 1
            end if

            if (mu_face > MU_MAX) then
                print '(A,I6,A,ES12.5)', 'viscFlux: large mu at face ', i, ' mu=', mu_face
            end if
            
            ! Viscous coefficients
            lambda_v = -2.0d0 / 3.0d0 * mu_face
            kappa = mu_face * cp / Prandtl

            !------------------------------------------------------------
            ! Build M matrices
            !------------------------------------------------------------
            Mxx = 0.0d0
            Mxy = 0.0d0
            Myx = 0.0d0
            Myy = 0.0d0

            Mxx(2, 2) = lambda_v + 2.0d0 * mu_face
            Mxx(3, 3) = mu_face
            Mxx(4, 2) = u_face * (lambda_v + 2.0d0 * mu_face)
            Mxx(4, 3) = v_face * mu_face
            Mxx(4, 4) = kappa

            Mxy(2, 3) = lambda_v
            Mxy(3, 2) = mu_face
            Mxy(4, 2) = v_face * mu_face
            Mxy(4, 3) = u_face * lambda_v

            Myx(2, 3) = mu_face         ! <- fixed typo (was 'muface')
            Myx(3, 2) = lambda_v
            Myx(4, 2) = v_face * lambda_v
            Myx(4, 3) = u_face * mu_face

            Myy(2, 2) = mu_face
            Myy(3, 3) = lambda_v + 2.0d0 * mu_face
            Myy(4, 2) = u_face * mu_face
            Myy(4, 3) = v_face * (lambda_v + 2.0d0 * mu_face)
            Myy(4, 4) = kappa

            !------------------------------------------------------------
            ! Form rotated M' matrix
            !------------------------------------------------------------
            Mdash = Mxx * nx**2 + (Mxy + Myx) * nx * ny + Myy * ny**2

            !------------------------------------------------------------
            ! Form primitive variable vector W = [ρ, u, v, T]
            !------------------------------------------------------------
            W_L(1) = rL
            W_L(2) = uL
            W_L(3) = vL
            W_L(4) = TL

            W_R(1) = rR
            W_R(2) = uR
            W_R(3) = vR
            W_R(4) = TR

            !------------------------------------------------------------
            ! Compute gradient in normal direction
            !------------------------------------------------------------
            dW_dn(:) = (W_R(:) - W_L(:)) / dn
            
            ! >>> CHANGED: for zones 1 and 3 the stored face normal points
            ! INWARD (toward CL), so the ghost lies on the -n side of the face.
            ! (W_ghost - W_CL)/dn therefore gives the gradient in the -n
            ! direction; negate to get the physical gradient in the +n direction.
            ! Zones 2, 4 and all interior faces have the ghost/CR on the +n
            ! side and are correct as-is.
            ! Without this fix the wall drag acts in the wrong direction:
            ! the boundary layer accelerates instead of decelerates.
            if (face%zn(i) == 1 .or. face%zn(i) == 3) then
                dW_dn(:) = -dW_dn(:)
            end if
            
            ! Track max gradients
            do k = 1, 4
                max_dW(k) = max(max_dW(k), abs(dW_dn(k)))
            end do

            !------------------------------------------------------------
            ! Viscous flux: Fv = M' * ∂W/∂n * S
            !------------------------------------------------------------
            Fv(:, i) = matmul(Mdash, dW_dn) * Sf

         
            ! Track max fluxes
            max_Fv_mass = max(max_Fv_mass, abs(Fv(1,i)))
            max_Fv_xmom = max(max_Fv_xmom, abs(Fv(2,i)))
            max_Fv_ymom = max(max_Fv_ymom, abs(Fv(3,i)))
            max_Fv_energy = max(max_Fv_energy, abs(Fv(4,i)))
            
            ! If an extremely large flux appears, emit a compact diagnostic
            if (maxval(abs(Fv(:,i))) > FLUX_MAG_MAX) then
                print *, 'viscFlux: HUGE Fv at face', i, 'Fv=', Fv(:,i)
                ! optionally: stop 1
            end if
            
        !     ! One-time detailed debug for a selected face
        !     if (i == debug_face .and. first_call) then
        !         print *, '========== DETAILED FACE DEBUG (face', i, ') =========='
        !         print *, 'Face type:', face%ftype(i)
        !         print *, 'CL, CR:', CL, CR
        !         print *, 'Face normal (nx, ny):', nx, ny
        !         print *, 'Face area Sf:', Sf
        !         print *, 'Distance dn:', dn
        !         print *, ''
        !         print *, 'Left state (L):'
        !         print *, '  rho_L, u_L, v_L, T_L:', rL, uL, vL, TL
        !         print *, 'Right state (R):'
        !         print *, '  rho_R, u_R, v_R, T_R:', rR, uR, vR, TR
        !         print *, ''
        !         print *, 'Face averages:'
        !         print *, '  u_face, v_face, T_face:', u_face, v_face, T_face
        !         print *, '  mu_face:', mu_face
        !         print *, '  lambda_v:', lambda_v
        !         print *, '  kappa:', kappa
        !         print *, ''
        !         print *, 'Gradients dW/dn:'
        !         print *, '  drho/dn, du/dn, dv/dn, dT/dn:', dW_dn
        !         print *, ''
        !         print *, 'Viscous flux Fv (after Sf):'
        !         print *, '  ', Fv(:, i)
        !         print *, '================================================'
        !         print *, ''
        !     end if

        end do  ! faces loop

        ! first_call = .false.

        ! !================================================================
        ! ! Print diagnostic summary
        ! !================================================================
        ! print *, ''
        ! print *, '========== VISCOUS FLUX DIAGNOSTICS =========='
        ! print *, 'Interior faces:', n_interior
        ! print *, 'Boundary faces:', n_boundary
        ! print *, ''
        ! print *, 'Distance range:'
        ! print '(A,1X,ES12.5)', '  min dn: ', min_dn
        ! print '(A,1X,ES12.5)', '  max dn: ', max_dn
        ! print *, ''
        ! print *, 'Viscosity range:'
        ! print '(A,1X,ES12.5)', '  min mu: ', min_mu
        ! print '(A,1X,ES12.5)', '  max mu: ', max_mu
        ! print *, ''
        ! print *, 'Maximum gradients |dW/dn|:'
        ! print '(A,1X,4E12.5)', '  |drho/dn|, |du/dn|, |dv/dn|, |dT/dn| = ', max_dW
        ! print *, ''
        ! print *, 'Maximum viscous fluxes |Fv|:'
        ! print '(A,1X,ES12.5)', '  |Fv_mass|:  ', max_Fv_mass
        ! print '(A,1X,ES12.5)', '  |Fv_xmom|:  ', max_Fv_xmom
        ! print '(A,1X,ES12.5)', '  |Fv_ymom|:  ', max_Fv_ymom
        ! print '(A,1X,ES12.5)', '  |Fv_energy|:', max_Fv_energy
        ! print *, '=============================================='
        ! print *, ''
        
    end subroutine viscFlux

    subroutine sutherland(T, mu)
        implicit none
        real(8), intent(in)  :: T
        real(8), intent(out) :: mu
        real(8) :: mu_ref, T_ref, S
        
        mu_ref = 1.458d-6
        T_ref = 273.15d0
        S = 110.4d0
        
        mu = mu_ref * (T / T_ref)**1.5d0 * (T_ref + S) / (T + S)
        
    end subroutine sutherland

end module visc_fluxes