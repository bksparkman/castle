subroutine A_jacobian_calc(u,v,rho,P,gamma,Nx,Ny,A_jacobian_plus,A_jacobian_minus,nxi,nyi)
    implicit none
    integer, intent(in) :: Nx, Ny
    real(8), intent(in) :: gamma
    real(8), dimension(Nx+2,Ny+2), intent(in) :: u, v, rho, P
    real(8), dimension(Nx+1,Ny),   intent(in) :: nxi, nyi
    real(8), dimension(4,4,Nx+1,Ny), intent(out) :: A_jacobian_plus, A_jacobian_minus
    integer :: i,j
    real(8) :: rhoL,uL,vL,PL,rhoR,uR,vR,PR
    real(8) :: ravg,uavg,vavg,Pavg
    real(8) :: Aplus(4,4), Aminus(4,4)
    do j = 1, Ny
        do i = 1, Nx+1
            rhoL = rho(i,  j+1); uL = u(i,  j+1); vL = v(i,  j+1); PL = P(i,  j+1)
            rhoR = rho(i+1,j+1); uR = u(i+1,j+1); vR = v(i+1,j+1); PR = P(i+1,j+1)
            ! average state for the face
            ravg = 0.5d0*(rhoL + rhoR)
            uavg = 0.5d0*(uL   + uR)
            vavg = 0.5d0*(vL   + vR)
            Pavg = 0.5d0*(PL   + PR)
            call build_jacobian_normal(ravg,uavg,vavg,Pavg,gamma, &
                                       nxi(i,j),nyi(i,j),Aplus,Aminus)
            A_jacobian_plus(:,:,i,j)  = Aplus
            A_jacobian_minus(:,:,i,j) = Aminus
        end do
    end do
end subroutine A_jacobian_calc
subroutine B_jacobian_calc(u,v,rho,P,gamma,Nx,Ny,B_jacobian_plus,B_jacobian_minus,nxj,nyj)
    implicit none
    integer, intent(in) :: Nx, Ny
    real(8), intent(in) :: gamma
    real(8), dimension(Nx+2,Ny+2), intent(in) :: u, v, rho, P
    real(8), dimension(Nx,Ny+1),   intent(in) :: nxj, nyj
    real(8), dimension(4,4,Nx,Ny+1), intent(out) :: B_jacobian_plus, B_jacobian_minus
    integer :: i,j
    real(8) :: rhoB,uB,vB,PB,rhoT,uT,vT,PT
    real(8) :: ravg,uavg,vavg,Pavg
    real(8) :: Aplus(4,4), Aminus(4,4)
    do j = 1, Ny+1
        do i = 1, Nx
            rhoB = rho(i+1,j  ); uB = u(i+1,j  ); vB = v(i+1,j  ); PB = P(i+1,j  )
            rhoT = rho(i+1,j+1); uT = u(i+1,j+1); vT = v(i+1,j+1); PT = P(i+1,j+1)
            ravg = 0.5d0*(rhoB + rhoT)
            uavg = 0.5d0*(uB   + uT)
            vavg = 0.5d0*(vB   + vT)
            Pavg = 0.5d0*(PB   + PT)
            call build_jacobian_normal(ravg,uavg,vavg,Pavg,gamma, &
                                       nxj(i,j),nyj(i,j),Aplus,Aminus)
            B_jacobian_plus(:,:,i,j)  = Aplus
            B_jacobian_minus(:,:,i,j) = Aminus
        end do
    end do
end subroutine B_jacobian_calc
subroutine build_jacobian_normal(rho,u,v,P,gamma,nx,ny,Aplus,Aminus)
    implicit none
    real(8), intent(in)  :: rho,u,v,P,gamma,nx,ny
    real(8), intent(out) :: Aplus(4,4), Aminus(4,4)
    ! local variables
    real(8) :: a, beta, alpha, uprime
    real(8) :: lam1, lam2, lam3, lam4
    real(8) :: a1, a2, a3, a4, absl
    real(8), parameter :: eps0 = 0.3d0
    real(8) :: R(4,4), S(4,4), Ca(4,4), invR(4,4)
    real(8) :: LamPlus(4,4), LamMinus(4,4), tmp(4,4)
    beta  = gamma - 1.0d0
    a     = sqrt(gamma*P/rho)
    alpha = 0.5d0*(u*u + v*v)
    uprime = u*nx + v*ny
    ! --- Build S (primitive→conservative) and Ca (rotation to normal/tangent) ---
    S = 0.0d0
    S(1,1) = 1.0d0
    S(2,1) = -u/rho;  S(2,2) = 1.0d0/rho
    S(3,1) = -v/rho;  S(3,3) = 1.0d0/rho
    S(4,1) = alpha*beta; S(4,2) = -u*beta; S(4,3) = -v*beta; S(4,4) = beta
    Ca = 0.0d0
    Ca(1,1) = 1.0d0;       Ca(1,4) = -1.0d0/(a*a)
    Ca(2,2) = rho*a*nx;    Ca(2,3) = rho*a*ny;    Ca(2,4) = 1.0d0
    Ca(3,2) = -ny;         Ca(3,3) =  nx
    Ca(4,2) = -rho*a*nx;   Ca(4,3) = -rho*a*ny;   Ca(4,4) = 1.0d0
    R = matmul(Ca,S)
    ! --- Eigenvalues in normal direction (with entropy fix like Lam) ---
    lam1 = uprime
    lam2 = uprime + a
    lam3 = uprime
    lam4 = uprime - a
    ! limiter for each eigenvalue
    absl = dabs(lam1); if (absl >= eps0) then; a1 = absl
                     else; a1 = 0.5d0*((lam1*lam1)/eps0 + eps0); end if
    absl = dabs(lam2); if (absl >= eps0) then; a2 = absl
                     else; a2 = 0.5d0*((lam2*lam2)/eps0 + eps0); end if
    absl = dabs(lam3); if (absl >= eps0) then; a3 = absl
                     else; a3 = 0.5d0*((lam3*lam3)/eps0 + eps0); end if
    absl = dabs(lam4); if (absl >= eps0) then; a4 = absl
                     else; a4 = 0.5d0*((lam4*lam4)/eps0 + eps0); end if
    LamPlus  = 0.0d0
    LamMinus = 0.0d0
    LamPlus(1,1)  = 0.5d0*(lam1 + a1)
    LamPlus(2,2)  = 0.5d0*(lam2 + a2)
    LamPlus(3,3)  = 0.5d0*(lam3 + a3)
    LamPlus(4,4)  = 0.5d0*(lam4 + a4)
    LamMinus(1,1) = 0.5d0*(lam1 - a1)
    LamMinus(2,2) = 0.5d0*(lam2 - a2)
    LamMinus(3,3) = 0.5d0*(lam3 - a3)
    LamMinus(4,4) = 0.5d0*(lam4 - a4)
    ! --- Invert R and form A± = R^{-1} Λ± R ---
    call mat_inv4(R,invR)
    tmp    = matmul(LamPlus,R)
    Aplus  = matmul(invR,tmp)
    tmp    = matmul(LamMinus,R)
    Aminus = matmul(invR,tmp)
end subroutine build_jacobian_normal