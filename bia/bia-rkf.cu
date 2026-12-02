/**
 * Device-side 6-stage, 5th-order Runge-Kutta-Fehlberg (RKF45) adaptive ODE
 * integrator for planar two-body Coulomb/gravitational scattering.
 *
 * Reference:
 *   E. Fehlberg, "Low-Order Classical Runge-Kutta Formulas with Stepsize
 *   Control and Their Application to Some Heat Transfer Problems,"
 *   NASA Technical Report R-315, July 1969.
 */

#pragma once

__device__ __constant__ int    MAX_ITER  = 100000;
__device__ __constant__ double MIN_LIMIT = 1e-300, EPS_MIN = 1e-15;
__device__ __constant__ double REL_ERR   = 0,      ABS_ERR = 1e-14;

__device__ __constant__ double
    NODE_C2 = 1e0 / 4,     NODE_C3 = 3e0 / 8,      NODE_C4 = 12e0 / 13,   NODE_C5 = 1e0,       NODE_C6 = 1e0 / 2,
    A21     = 1e0 / 4,     A31     = 3e0 / 32,     A32     = 9e0 / 32,
    A41     = 1932e0 / 2197, A42   = -7200e0 / 2197, A43   = 7296e0 / 2197,
    A51     = 439e0 / 216, A52     = -8e0,         A53     = 3680e0 / 513, A54    = -845e0 / 4104,
    A61     = -8e0 / 27,   A62     = 2e0,          A63     = -3544e0 / 2565, A64  = 1859e0 / 4104, A65   = -11e0 / 40,
    B1      = 16e0 / 135,  B3      = 6656e0 / 12825, B4    = 28561e0 / 56430, B5  = -9e0 / 50,   B6      = 2e0 / 55,
    E1      = 1e0 / 360,   E3      = -128e0 / 4275, E4     = -2197e0 / 75240, E5  = 1e0 / 50,    E6      = 2e0 / 55;

// Right-hand side of planar two-body equations of motion: dy/dt = f(t, y)
__device__
void eval_two_body_rhs(const double t, const double *y, double *dydt)
{
    double rsq           = y[0] * y[0] + y[1] * y[1];
    double inv_r3_scaled = eps_th / (rsq * sqrt(rsq));
    dydt[0] = y[2];
    dydt[1] = y[3];
    dydt[2] = y[0] * inv_r3_scaled;
    dydt[3] = y[1] * inv_r3_scaled;
}

__device__
void rkf_step_2body(const int eval_err_flag, const double t, const double h,
                    double *y0, double *yn, double *err, double *wk)
{
    eval_two_body_rhs(t,               y0,      wk);
    for (int i = 0; i < 4; i++) { wk[24 + i] = y0[i] + h * (A21 * wk[i]); }

    eval_two_body_rhs(t + NODE_C2 * h, wk + 24, wk + 4);
    for (int i = 0; i < 4; i++) { wk[28 + i] = y0[i] + h * (A31 * wk[i] + A32 * wk[4 + i]); }

    eval_two_body_rhs(t + NODE_C3 * h, wk + 28, wk + 8);
    for (int i = 0; i < 4; i++) { wk[32 + i] = y0[i] + h * (A41 * wk[i] + A42 * wk[4 + i] + A43 * wk[8 + i]); }

    eval_two_body_rhs(t + NODE_C4 * h, wk + 32, wk + 12);
    for (int i = 0; i < 4; i++) { wk[36 + i] = y0[i] + h * (A51 * wk[i] + A52 * wk[4 + i] + A53 * wk[8 + i] + A54 * wk[12 + i]); }

    eval_two_body_rhs(t + NODE_C5 * h, wk + 36, wk + 16);
    for (int i = 0; i < 4; i++) { wk[40 + i] = y0[i] + h * (A61 * wk[i] + A62 * wk[4 + i] + A63 * wk[8 + i] + A64 * wk[12 + i] + A65 * wk[16 + i]); }

    eval_two_body_rhs(t + NODE_C6 * h, wk + 40, wk + 20);
    for (int i = 0; i < 4; i++) { yn[i]      = y0[i] + h * (B1 * wk[i] + B3 * wk[8 + i] + B4 * wk[12 + i] + B5 * wk[16 + i] + B6 * wk[20 + i]); }

    if (eval_err_flag == 1) {
        for (int i = 0; i < 4; i++) {
            err[i] = h * (E1 * wk[i] + E3 * wk[8 + i] + E4 * wk[12 + i] + E5 * wk[16 + i] + E6 * wk[20 + i]);
        }
    }
}

__device__
void rkf_full_step_2body(const double t, const double h,
                         double *y0, double *yn, double *err, double *wk)
{
    int eval_err_flag = 1;
    rkf_step_2body(eval_err_flag, t, h, y0, yn, err, wk);
}

__device__
void rkf_half_steps_2body(const double t, const double h,
                          double *y0, double *yn, double *err, double *wk)
{
    double t_sub = t, h_sub = h / 2;
    int eval_err_flag = 0;
    rkf_step_2body(eval_err_flag, t_sub, h_sub, y0, yn, err, wk);
    t_sub += h_sub;
    for (int i = 0; i < 4; i++) y0[i] = yn[i];
    rkf_step_2body(eval_err_flag, t_sub, h_sub, y0, yn, err, wk);
}

__device__
void rkf_device(const double *y_init, double *y_out)
{
    double y_half[4] = { y_init[0], y_init[1], y_init[2], y_init[3] };
    double y_local0[4], y_localn[4], err_vec[4], work[44];

    for (int i = 0; i < 4; i++) y_local0[i] = y_half[i];

    double t_curr = 0;
    eval_two_body_rhs(t_curr, y_local0, work);

    double min_tol_ratio = 1e+75;
    bool has_nonzero_deriv = false;
    for (int i = 0; i < 4; i++) {
        if (fabs(work[i]) > MIN_LIMIT) {
            double tol = REL_ERR * fabs(y_local0[i]) + ABS_ERR;
            min_tol_ratio = min(min_tol_ratio, fabs(tol / work[i]));
            has_nonzero_deriv = true;
        }
    }

    double h;
    double h_min = EPS_MIN * DT;
    if (!has_nonzero_deriv) {
        h = h_min;
    } else {
        h = min(DT / 100, pow(min_tol_ratio, 0.2));
    }

    // Main adaptive time-stepping loop
    for (int iter = 0; iter < MAX_ITER; iter++) {
        rkf_full_step_2body(t_curr, h, y_local0, y_localn, err_vec, work);

        double err_ratio = 0;
        for (int i = 0; i < 4; i++) {
            double tol_scale = REL_ERR * (fabs(y_local0[i]) + fabs(y_localn[i])) / 2 + ABS_ERR;
            if (tol_scale < MIN_LIMIT) {
                iter = MAX_ITER;
                break;
            } else {
                err_ratio = max(err_ratio, fabs(err_vec[i]) / tol_scale);
            }
        }

        if (err_ratio > 1) {
            // Step rejected: reduce adaptive step size h
            if (err_ratio >= 59049) {
                h *= 0.1;
            } else {
                h *= 0.9 / pow(err_ratio, 0.2);
            }
            if (h <= EPS_MIN) {
                iter = MAX_ITER;
                break;
            }
            {
                iter = MAX_ITER;
            }
        } else if (t_curr + h < DT) {
            // Step accepted: advance to next integration sub-interval
            rkf_half_steps_2body(t_curr, h, y_half, y_out, err_vec, work);
            t_curr += h;
            for (int i = 0; i < 4; i++) {
                y_local0[i] = y_localn[i];
                y_half[i]   = y_out[i];
            }
            if (err_ratio <= 1.889568e-4) {
                h *= 5.0;
            } else {
                h *= 0.9 / pow(err_ratio, 0.2);
            }
        } else {
            // Final step reaching target interval DT
            h = DT - t_curr;
            rkf_full_step_2body(t_curr, h, y_local0, y_localn, err_vec, work);
            rkf_half_steps_2body(t_curr, h, y_half, y_out, err_vec, work);
            for (int i = 0; i < 4; i++) {
                y_local0[i] = y_localn[i];
                y_half[i]   = y_out[i];
            }
            iter = MAX_ITER;
            break;
        }
    }
}
