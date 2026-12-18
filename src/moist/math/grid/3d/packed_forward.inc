! Shared by both precisions. The calling routine supplies the real kind rp.
      integer :: nkx, nky, nkz, mx, my, ax, ay, az, nv, ip, c1, c2, nt
      integer :: k_yz, p_pos_yz, p_neg_yz, ik, ip_pos, ip_neg
      real(rp) :: pr, pi_v, qr, qi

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
            !$omp private(az, ay, ax, k_yz, p_pos_yz, p_neg_yz, ik, ip_pos, ip_neg, pr, pi_v, qr, qi)
            do az = 0, nkz - 1
               do ay = 0, nky - 1
                  k_yz = 1 + nkx*(ay + nky*az)
                  p_pos_yz = 1 + mx*(ay + my*az)
                  p_neg_yz = 1 + mx*((nky - ay) + my*(nkz - az))
                  do ax = 0, nkx - 1
                     ik = k_yz + ax
                     ip_pos = p_pos_yz + ax
                     ip_neg = p_neg_yz + (nkx - ax)
                     pr = real(fk_pad(ip_pos, ip), rp)
                     pi_v = real(aimag(fk_pad(ip_pos, ip)), rp)
                     qr = real(fk_pad(ip_neg, ip), rp)
                     qi = real(aimag(fk_pad(ip_neg, ip)), rp)
                     f_k(ik, c1) = cmplx(0.5_rp*(pr + qr), 0.5_rp*(pi_v - qi), rp)
                     f_k(ik, c2) = cmplx(0.5_rp*(pi_v + qi), 0.5_rp*(qr - pr), rp)
                  end do
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do schedule(static) num_threads(nt) private(az, ay, ax, k_yz, p_pos_yz)
            do az = 0, nkz - 1
               do ay = 0, nky - 1
                  k_yz = 1 + nkx*(ay + nky*az)
                  p_pos_yz = 1 + mx*(ay + my*az)
                  do ax = 0, nkx - 1
                     f_k(k_yz + ax, c1) = fk_pad(p_pos_yz + ax, ip)
                  end do
               end do
            end do
            !$omp end parallel do
         end if
      end do
