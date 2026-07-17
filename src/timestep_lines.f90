module timestep_lines
    ! DPLR line relaxation (Phase 4 split from timestep.f90): the one
    ! consumer of cell_conn_t's structured face-family neighbors
    ! (faceL/faceR/faceB/faceT/faceK1/faceK2) and each cell's logical
    ! (ic,jc,kc) index. This is genuinely structured -- lines are built by
    ! walking fixed i, varying j -- and per CLAUDE.md's design constraint
    ! stays structured-only rather than moving to the shared physics
    ! layer. Its generic building blocks (build_implicit_diag,
    ! block_tridiag) stay in physics/timestep.f90 and are reused here.
    use grid_io
    use timestep, only: build_implicit_diag, block_tridiag
    implicit none

    contains

    !----------------------------------------------------------------
    ! DPLR line relaxation (paper Eq. 3-4 / chapter Eq. 52).
    ! The j-direction (body-normal: wall is the j=1 boundary on the
    ! ramp, cylinder and plate grids) couplings stay on the left-hand
    ! side, giving one block-tridiagonal system per (i,k) line; the
    ! off-line i- and k-direction couplings are both lagged by one
    ! relaxation step:
    !   k = 0:      T dU(0) = duex                     (no i/k-coupling)
    !   k = 1..kmax: T dU(k) = duex - Offdiag_i dU(k-1) - Offdiag_k dU(k-1)
    ! Lines come from each cell's stored logical (ic,jc,kc) index -- no
    ! unstructured neighbor search. (2D: kc==1 everywhere and
    ! faceK1/faceK2 are both boundary faces, so Offdiag_k is identically
    ! zero and this reduces exactly to the original i-only lagging.)
    !----------------------------------------------------------------
    subroutine dplr_lines(ugrid, face, fconn, cconn, neq, Ap, Am, E_mat, dt, kmax, duex, deltaU)
        type(grid_t), intent(in) :: ugrid
        type(face_t),  intent(in) :: face
        type(face_conn_t),  intent(in) :: fconn
        type(cell_conn_t),  intent(in) :: cconn
        integer, intent(in)         :: neq
        real(8), intent(in)         :: Ap(neq,neq,ugrid%nff), Am(neq,neq,ugrid%nff)
        real(8), intent(in)         :: E_mat(neq,neq,ugrid%nff), dt
        integer, intent(in)         :: kmax
        real(8), intent(in)         :: duex(neq, ugrid%nel)
        real(8), intent(out)        :: deltaU(neq, ugrid%nel)

        real(8), allocatable :: D(:,:,:), suba(:,:,:), supa(:,:,:)
        real(8), allocatable :: rhs(:,:), dU_old(:,:)
        real(8), allocatable :: al(:,:,:), bl(:,:,:), cl(:,:,:), rl(:,:), xl(:,:)
        integer, allocatable :: cell_at(:,:,:)
        integer :: nlin, npt, nk, c, f, k, il, ik, j, nbr
        logical :: has_k

        ! The 2D grid pipeline's gridconn never allocates faceK1/faceK2
        ! (no third face family exists there) -- only gridconn3d does.
        ! Guard on that instead of on nk, since this routine is shared
        ! by both drivers verbatim.
        has_k = allocated(cconn%faceK1)

        nlin = maxval(ugrid%ic)
        npt  = maxval(ugrid%jc)
        nk   = maxval(ugrid%kc)

        ! Map logical (j, i, k) -> unstructured cell index. One relaxation
        ! line is one (i,k) pair, walking the full j -- kc is a genuine
        ! third index here (not folded into ic/jc), since for a true 3D
        ! grid every k-layer shares the same (ic,jc) range and would
        ! otherwise collide into the same cell_at slot (2D: nk==1, this
        ! reduces exactly to the original (j,i) map).
        allocate(cell_at(npt, nlin, nk))
        cell_at(:,:,:) = -1
        do c = 1, ugrid%nel
            cell_at(ugrid%jc(c), ugrid%ic(c), ugrid%kc(c)) = c
        end do
        if (any(cell_at < 0)) then
            print *, 'ERROR: dplr_lines needs a full logical (i,j,k) cell block'
            stop 1
        end if

        allocate(D(neq,neq,ugrid%nel), suba(neq,neq,ugrid%nel), supa(neq,neq,ugrid%nel))
        allocate(rhs(neq,ugrid%nel), dU_old(neq,ugrid%nel))
        allocate(al(neq,neq,npt), bl(neq,neq,npt), cl(neq,neq,npt), rl(neq,npt), xl(neq,npt))

        call build_implicit_diag(ugrid, face, fconn, neq, Ap, Am, E_mat, dt, D)

        ! Per-cell sub/super-diagonal blocks (coupling to the j-1 / j+1
        ! cell of the same line) through the bottom/top faces. Boundary
        ! j-faces are already folded into D. The generic CL/CR test keeps
        ! this independent of any assumed face orientation.
        suba(:,:,:) = 0.0d0
        supa(:,:,:) = 0.0d0
        do c = 1, ugrid%nel
            f = cconn%faceB(c)
            if (face%ftype(f) == 0) then
                call offdiag_block(neq, face, fconn, Ap, Am, f, c, suba(:,:,c), nbr)
                if (nbr /= cell_at(ugrid%jc(c)-1, ugrid%ic(c), ugrid%kc(c))) then
                    print *, 'ERROR: line construction mismatch (bottom), cell', c
                    stop 1
                end if
            end if
            f = cconn%faceT(c)
            if (face%ftype(f) == 0) then
                call offdiag_block(neq, face, fconn, Ap, Am, f, c, supa(:,:,c), nbr)
                if (nbr /= cell_at(ugrid%jc(c)+1, ugrid%ic(c), ugrid%kc(c))) then
                    print *, 'ERROR: line construction mismatch (top), cell', c
                    stop 1
                end if
            end if
        end do

        dU_old(:,:) = 0.0d0
        deltaU(:,:) = 0.0d0

        do k = 0, kmax
            ! Right-hand side: residual plus lagged i-direction coupling
            rhs(:,:) = duex(:,:)
            if (k > 0) then
                do c = 1, ugrid%nel
                    f = cconn%faceL(c)
                    if (face%ftype(f) == 0) call subtract_lagged(neq, face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                    f = cconn%faceR(c)
                    if (face%ftype(f) == 0) call subtract_lagged(neq, face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                    ! k-direction neighbors (3D driver only -- see has_k
                    ! above; the 2D driver's cconn has no faceK1/faceK2
                    ! at all, so this must not execute there).
                    if (has_k) then
                        f = cconn%faceK1(c)
                        if (face%ftype(f) == 0) call subtract_lagged(neq, face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                        f = cconn%faceK2(c)
                        if (face%ftype(f) == 0) call subtract_lagged(neq, face, fconn, Ap, Am, f, c, dU_old, rhs(:,c))
                    end if
                end do
            end if

            ! One block-tridiagonal solve per line (independent lines:
            ! this is the data-parallel property). Lines are enumerated
            ! over every (il, ik) pair -- 2D has nk==1 so this is a single
            ! trivial outer pass, unchanged in kind from before.
            do il = 1, nlin
                do ik = 1, nk
                    do j = 1, npt
                        c = cell_at(j, il, ik)
                        al(:,:,j) = suba(:,:,c)
                        bl(:,:,j) = D(:,:,c)
                        cl(:,:,j) = supa(:,:,c)
                        rl(:,j)   = rhs(:,c)
                    end do
                    call block_tridiag(neq, npt, al, bl, cl, rl, xl)
                    do j = 1, npt
                        deltaU(:, cell_at(j, il, ik)) = xl(:,j)
                    end do
                end do
            end do

            dU_old(:,:) = deltaU(:,:)
        end do

        deallocate(D, suba, supa, rhs, dU_old, al, bl, cl, rl, xl, cell_at)
    end subroutine dplr_lines

    ! Off-diagonal block of row c through interior face f, and the
    ! neighbor cell it multiplies:
    !   c = CL: block = +Sf A-_f, neighbor = CR
    !   c = CR: block = -Sf A+_f, neighbor = CL
    subroutine offdiag_block(neq, face, fconn, Ap, Am, f, c, blk, nbr)
        integer, intent(in) :: neq
        type(face_t), intent(in) :: face
        type(face_conn_t), intent(in) :: fconn
        real(8), intent(in)        :: Ap(:,:,:), Am(:,:,:)
        integer, intent(in)        :: f, c
        real(8), intent(out)       :: blk(neq,neq)
        integer, intent(out)       :: nbr

        if (fconn%CL(f) == c) then
            blk = face%ss(f) * Am(:,:,f)
            nbr = fconn%CR(f)
        else
            blk = -face%ss(f) * Ap(:,:,f)
            nbr = fconn%CL(f)
        end if
    end subroutine offdiag_block

    ! rhs_c -= (off-diagonal block through f) * dU_old(neighbor)
    subroutine subtract_lagged(neq, face, fconn, Ap, Am, f, c, dU_old, rhs_c)
        integer, intent(in) :: neq
        type(face_t), intent(in) :: face
        type(face_conn_t), intent(in) :: fconn
        real(8), intent(in)        :: Ap(:,:,:), Am(:,:,:), dU_old(:,:)
        integer, intent(in)        :: f, c
        real(8), intent(inout)     :: rhs_c(neq)

        if (fconn%CL(f) == c) then
            rhs_c = rhs_c - face%ss(f) * matmul(Am(:,:,f), dU_old(:, fconn%CR(f)))
        else
            rhs_c = rhs_c + face%ss(f) * matmul(Ap(:,:,f), dU_old(:, fconn%CL(f)))
        end if
    end subroutine subtract_lagged

end module timestep_lines
