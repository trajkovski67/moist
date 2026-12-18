! Shared by both precisions. The calling routine supplies the real kind rp.
      integer :: nkx, nky, nkz, mx, my, ax, ay, az, nv, ip, c1, c2, nt
      integer :: p_yz, k_pos_yz, k_neg_yz, ik_pos, ik_neg
      logical :: has_pos_yz, has_neg_yz
      real(rp) :: ar, ai, br, bi, cr, ci, dr_v, di_v

      nkx = grid%nkx
      nky = grid%nky
      nkz = grid%nkz
      mx = nkx + 1
      my = nky + 1
      nv = size(f_k, 2)
      nt = grid%team_size()

      do ip = 1, size(fk_pad, 2)
         c1 = 2*ip - 1
         c2 = 2*ip
         if (c2 <= nv) then
            !$omp parallel do schedule(static) num_threads(nt) &
            !$omp private(az, ay, ax, p_yz, k_pos_yz, k_neg_yz, ik_pos, ik_neg, &
            !$omp& has_pos_yz, has_neg_yz, ar, ai, br, bi, cr, ci, dr_v, di_v)
            do az = 0, nkz
               do ay = 0, nky
                  p_yz = 1 + mx*(ay + my*az)
                  has_pos_yz = (az < nkz) .and. (ay < nky)
                  has_neg_yz = (az > 0) .and. (ay > 0)
                  if (has_pos_yz .and. has_neg_yz) then
                     k_pos_yz = 1 + nkx*(ay + nky*az)
                     k_neg_yz = 1 + nkx*((nky - ay) + nky*(nkz - az))
                     ar = real(f_k(k_pos_yz, c1), rp)
                     ai = real(aimag(f_k(k_pos_yz, c1)), rp)
                     br = real(f_k(k_pos_yz, c2), rp)
                     bi = real(aimag(f_k(k_pos_yz, c2)), rp)
                     fk_pad(p_yz, ip) = cmplx(0.5_rp*(ar - bi), 0.5_rp*(ai + br), rp)
                     do ax = 1, nkx - 1
                        ik_pos = k_pos_yz + ax
                        ik_neg = k_neg_yz + (nkx - ax)
                        ar = real(f_k(ik_pos, c1), rp)
                        ai = real(aimag(f_k(ik_pos, c1)), rp)
                        br = real(f_k(ik_pos, c2), rp)
                        bi = real(aimag(f_k(ik_pos, c2)), rp)
                        cr = real(f_k(ik_neg, c1), rp)
                        ci = real(aimag(f_k(ik_neg, c1)), rp)
                        dr_v = real(f_k(ik_neg, c2), rp)
                        di_v = real(aimag(f_k(ik_neg, c2)), rp)
                        fk_pad(p_yz + ax, ip) = cmplx( &
                           & 0.5_rp*(ar - bi + cr + di_v), &
                           & 0.5_rp*(ai + br - ci + dr_v), rp)
                     end do
                     cr = real(f_k(k_neg_yz, c1), rp)
                     ci = real(aimag(f_k(k_neg_yz, c1)), rp)
                     dr_v = real(f_k(k_neg_yz, c2), rp)
                     di_v = real(aimag(f_k(k_neg_yz, c2)), rp)
                     fk_pad(p_yz + nkx, ip) = cmplx(0.5_rp*(cr + di_v), 0.5_rp*(dr_v - ci), rp)
                  else if (has_pos_yz) then
                     k_pos_yz = 1 + nkx*(ay + nky*az)
                     do ax = 0, nkx - 1
                        ik_pos = k_pos_yz + ax
                        ar = real(f_k(ik_pos, c1), rp)
                        ai = real(aimag(f_k(ik_pos, c1)), rp)
                        br = real(f_k(ik_pos, c2), rp)
                        bi = real(aimag(f_k(ik_pos, c2)), rp)
                        fk_pad(p_yz + ax, ip) = cmplx(0.5_rp*(ar - bi), 0.5_rp*(ai + br), rp)
                     end do
                     fk_pad(p_yz + nkx, ip) = cmplx(0.0_rp, 0.0_rp, rp)
                  else if (has_neg_yz) then
                     k_neg_yz = 1 + nkx*((nky - ay) + nky*(nkz - az))
                     fk_pad(p_yz, ip) = cmplx(0.0_rp, 0.0_rp, rp)
                     do ax = 1, nkx
                        ik_neg = k_neg_yz + (nkx - ax)
                        cr = real(f_k(ik_neg, c1), rp)
                        ci = real(aimag(f_k(ik_neg, c1)), rp)
                        dr_v = real(f_k(ik_neg, c2), rp)
                        di_v = real(aimag(f_k(ik_neg, c2)), rp)
                        fk_pad(p_yz + ax, ip) = cmplx(0.5_rp*(cr + di_v), 0.5_rp*(dr_v - ci), rp)
                     end do
                  else
                     do ax = 0, nkx
                        fk_pad(p_yz + ax, ip) = cmplx(0.0_rp, 0.0_rp, rp)
                     end do
                  end if
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do schedule(static) num_threads(nt) private(az, ay, ax, p_yz, k_pos_yz)
            do az = 0, nkz
               do ay = 0, nky
                  p_yz = 1 + mx*(ay + my*az)
                  if (az < nkz .and. ay < nky) then
                     k_pos_yz = 1 + nkx*(ay + nky*az)
                     do ax = 0, nkx - 1
                        fk_pad(p_yz + ax, ip) = f_k(k_pos_yz + ax, c1)
                     end do
                     fk_pad(p_yz + nkx, ip) = cmplx(0.0_rp, 0.0_rp, rp)
                  else
                     do ax = 0, nkx
                        fk_pad(p_yz + ax, ip) = cmplx(0.0_rp, 0.0_rp, rp)
                     end do
                  end if
               end do
            end do
            !$omp end parallel do
         end if
      end do
