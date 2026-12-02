!> @file find_dXYUV_RKF.f90
!> @brief CPU-side 6-stage, 5th-order Runge-Kutta-Fehlberg (RKF45) adaptive
!>        ODE integrator for planar two-body relative motion.
!>
!> Reference:
!>   E. Fehlberg, "Low-Order Classical Runge-Kutta Formulas with Stepsize
!>   Control and Their Application to Some Heat Transfer Problems,"
!>   NASA Technical Report R-315, July 1969.

subroutine find_dXYUV_RKF( eps_th_, tend, y_init, y_out, err_max, ier )
   implicit real*8 ( a - h, o - z )
   ! y_init and y_out are relative coordinates and velocities; eps_th is the dimensionless interaction parameter
   integer, parameter         :: neq = 4
   real(8), parameter         :: rel_err = 0.0d0, abs_err = 1.0d-16  ! Tightening below 1d-10 has negligible effect
   real(8), dimension(neq)    :: y0, y_init, y_out, est_err, wk1, wk2, wk3
   real(8), dimension(neq,11) :: wk4
   real(8)                    :: step_size
   external eval_two_body_rhs_cpu

   y0        = y_init
   t0        = 0.0d0
   init_flag = 1

   call rkf_adaptive_cpu( neq, eval_two_body_rhs_cpu, t0, tend, y0, init_flag, &
                          rel_err, abs_err, y_out, est_err, n_eval, ier,       &
                          step_size, wk1, wk2, wk3, wk4 )
   err_max = maxval( est_err )
end subroutine find_dXYUV_RKF

!---------------------------------------------------------------------------------------------------

subroutine eval_two_body_rhs_cpu( t, y, dydt )
   ! Planar two-body relative equations of motion in (xi, eta) coordinates
   implicit real*8 ( a - z )
   real(8), dimension(4) :: y, dydt
   common / const / eps_th

   rsq           = y(1)**2 + y(2)**2
   inv_r3_scaled = eps_th / ( rsq * sqrt(rsq) )
   dydt(1) = y(3)
   dydt(3) = y(1) * inv_r3_scaled
   dydt(2) = y(4)
   dydt(4) = y(2) * inv_r3_scaled
end subroutine eval_two_body_rhs_cpu

!---------------------------------------------------------------------------------------------------

subroutine rkf_adaptive_cpu( neq, rhs_func, t0, tend, y_half, init_flag,       &
                             rel_err, abs_err, y_out, est_err, n_eval, ier,    &
                             step_size, y_local0, y_localn, err_vec, work )
   implicit real*8 ( a - h, o - z )
   external rhs_func
   dimension y_half(neq), y_out(neq), y_local0(neq), y_localn(neq),            &
             est_err(neq), err_vec(neq), work(neq,11)
   data max_iter / 100000 /
   data eps_min  / 1.0d-15 /

   if ( init_flag == 1 ) then
      ! Initialization on first call
      y_local0(:) = y_half(:)

      ! Estimate initial adaptive step size
      call rhs_func( t0, y_local0, work(1,1) )
      tol_ratio_min = huge( tol_ratio_min )
      do i = 1, neq
         if ( work(i,1) /= 0.0d0 ) then
            tol           = rel_err * abs( y_local0(i) ) + abs_err
            tol_ratio_min = min( tol_ratio_min, abs( tol / work(i,1) ) )
         end if
      end do
      h_min = eps_min * ( tend - t0 )
      if ( tol_ratio_min == huge( tol_ratio_min ) ) then
         step_size = h_min
      else
         step_size = min( ( tend - t0 ) / 100.0d0, tol_ratio_min**0.2d0 )
      end if

      init_flag = 2
      n_eval    = 1
   else
      n_eval    = 0
   end if

   ier    = 0
   t_curr = t0

   ! Main adaptive time-stepping loop
   do iter = 1, max_iter
      call rkf_full_step_2body_cpu( neq, rhs_func, t_curr, step_size, y_local0, y_localn, err_vec, work )
      n_eval = n_eval + 6

      ! Compute scaled local truncation error ratio
      err_ratio = 0.0d0
      do i = 1, neq
         tol_scale = rel_err / 2.0d0 * ( abs( y_local0(i) ) + abs( y_localn(i) ) ) + abs_err
         if ( tol_scale == 0.0d0 ) then
            go to 20000
         else
            err_ratio = max( err_ratio, abs( err_vec(i) ) / tol_scale )
         end if
      end do

      if ( err_ratio > 1.0d0 ) then
         ! Step rejected: reduce adaptive step size
         if ( err_ratio >= 59049.0d0 ) then
            step_size = 0.1d0 * step_size
         else
            step_size = 0.9d0 * step_size / err_ratio**0.2d0
         end if
         if ( step_size <= eps_min ) go to 30000
      else if ( t_curr + step_size < tend ) then
         ! Step accepted: advance with two half-steps for Richardson extrapolation
         call rkf_half_steps_2body_cpu( neq, rhs_func, t_curr, step_size, y_half, y_out, err_vec, work )
         n_eval      = n_eval + 12
         t_curr      = t_curr + step_size
         t0          = t_curr
         y_local0(:) = y_localn(:)
         y_half(:)   = y_out(:)

         ! Select next step size
         if ( err_ratio <= 1.889568d-4 ) then
            step_size = 5.0d0 * step_size
         else
            step_size = 0.9d0 * step_size / err_ratio**0.2d0
         end if
      else
         ! Final step reaching target end time tend
         step_size = tend - t_curr
         call rkf_full_step_2body_cpu ( neq, rhs_func, t_curr, step_size, y_local0, y_localn, err_vec, work )
         call rkf_half_steps_2body_cpu( neq, rhs_func, t_curr, step_size, y_half,   y_out,    err_vec, work )
         n_eval = n_eval + 18

         ! Richardson extrapolation error estimate
         est_err(:)  = ( y_localn(:) - y_out(:) ) / 31.0d0
         t0          = tend
         y_local0(:) = y_localn(:)
         y_half(:)   = y_out(:)
         return
      end if
   end do

10000 continue; ier = 10000; write(*,10001) t_curr; return
20000 continue; ier = 20000; write(*,20001) t_curr; return
30000 continue; ier = 30000; write(*,30001) t_curr; return

10001 format('(subr.-rkf) trouble(too many iterations)'           ,' at t = ', es15.7)
20001 format('(subr.-rkf) trouble(inappropriate error tolerance)',' at t = ', es15.7)
30001 format('(subr.-rkf) trouble(too small step size)'          ,' at t = ', es15.7)
end subroutine rkf_adaptive_cpu

!---------------------------------------------------------------------------------------------------

subroutine rkf_full_step_2body_cpu( neq, rhs_func, t, h, y0, yn, err_vec, work )
   implicit real*8 ( a - h, o - z )
   external rhs_func
   dimension y0(neq), yn(neq), err_vec(neq), work(neq,11)

   eval_err_flag = 1
   call rkf_stage_step_cpu( eval_err_flag, neq, rhs_func, t, h, y0, yn, err_vec,   &
                            work(1,1), work(1,2), work(1,3), work(1,4), work(1,5), &
                            work(1,6), work(1,7), work(1,8), work(1,9), work(1,10), work(1,11) )
   return
end subroutine rkf_full_step_2body_cpu

!---------------------------------------------------------------------------------------------------

subroutine rkf_half_steps_2body_cpu( neq, rhs_func, t, h, y0, yn, err_vec, work )
   implicit real*8 ( a - h, o - z )
   external rhs_func
   real(8) y0(neq), yn(neq), err_vec(neq), work(neq,11)

   t_sub         = t
   h_sub         = h / 2.0d0
   eval_err_flag = 0

   call rkf_stage_step_cpu( eval_err_flag, neq, rhs_func, t_sub, h_sub, y0, yn, err_vec, &
                            work(1,1), work(1,2), work(1,3), work(1,4), work(1,5),       &
                            work(1,6), work(1,7), work(1,8), work(1,9), work(1,10), work(1,11) )
   t_sub = t_sub + h_sub
   y0    = yn
   call rkf_stage_step_cpu( eval_err_flag, neq, rhs_func, t_sub, h_sub, y0, yn, err_vec, &
                            work(1,1), work(1,2), work(1,3), work(1,4), work(1,5),       &
                            work(1,6), work(1,7), work(1,8), work(1,9), work(1,10), work(1,11) )
   return
end subroutine rkf_half_steps_2body_cpu

!---------------------------------------------------------------------------------------------------

subroutine rkf_stage_step_cpu( eval_err_flag, neq, rhs_func, t, h, y0, yn, err_vec, &
                               k1, k2, k3, k4, k5, k6, w2, w3, w4, w5, w6 )
   implicit real*8 ( a - h, o - z )
   real(8), dimension(neq) :: y0, yn, k1, k2, k3, k4, k5, k6, err_vec, w2, w3, w4, w5, w6

   parameter( one = 1.0d0, two = 2.0d0, thr = 3.0d0, twl = 12.0d0 )
   parameter( c2  = one / 4.0d0, c3 = thr / 8.0d0, c4 = twl / 13.0d0, c5 = one, c6 = one / 2.0d0 )
   parameter( a21 = one / 4.0d0, &
              a31 = thr / 32.0d0,    a32 =     9.0d0 / 32.0d0, &
              a41 = 1932.0d0 / 2197.0d0, a42 = -7200.0d0 / 2197.0d0, a43 = 7296.0d0 / 2197.0d0, &
              a51 = 439.0d0 / 216.0d0,   a52 =    -8.0d0,            a53 = 3680.0d0 / 513.0d0, a54 = -845.0d0 / 4104.0d0, &
              a61 = -8.0d0 / 27.0d0,     a62 =     2.0d0,            a63 = -3544.0d0 / 2565.0d0, &
              a64 = 1859.0d0 / 4104.0d0, a65 =   -11.0d0 / 40.0d0 )
   parameter( b1  = 16.0d0 / 135.0d0, b3 = 6656.0d0 / 12825.0d0, b4 = 28561.0d0 / 56430.0d0, &
              b5  = -9.0d0 / 50.0d0,  b6 =    2.0d0 / 55.0d0 )
   parameter( e1  = one / 360.0d0,    e3 = -128.0d0 / 4275.0d0,  e4 = -2197.0d0 / 75240.0d0, &
              e5  = one / 50.0d0,     e6 =    two / 55.0d0 )

   call rhs_func( t,          y0, k1 ); w2 = y0 + h *   a21 * k1
   call rhs_func( t + c2 * h, w2, k2 ); w3 = y0 + h * ( a31 * k1 + a32 * k2 )
   call rhs_func( t + c3 * h, w3, k3 ); w4 = y0 + h * ( a41 * k1 + a42 * k2 + a43 * k3 )
   call rhs_func( t + c4 * h, w4, k4 ); w5 = y0 + h * ( a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4 )
   call rhs_func( t + c5 * h, w5, k5 ); w6 = y0 + h * ( a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5 )
   call rhs_func( t + c6 * h, w6, k6 ); yn = y0 + h * ( b1  * k1            + b3  * k3 + b4  * k4 + b5  * k5 + b6 * k6 )

   if ( eval_err_flag == 1 ) then
      err_vec = h * ( e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 )
   end if
end subroutine rkf_stage_step_cpu
