/**
 * 6-stage, 5th-order Runge-Kutta-Fehlberg (RKF45) adaptive ODE solver
 * for 3D N-body Coulomb/gravitational dynamics (CPU / CUDA hybrid).
 *
 * Reference:
 *   E. Fehlberg, "Low-Order Classical Runge-Kutta Formulas with Stepsize
 *   Control and Their Application to Some Heat Transfer Problems,"
 *   NASA Technical Report R-315, July 1969.
 */

#include <stdio.h>
#include <stdlib.h>
#include <algorithm>
#include <limits>

#define cutilSafeCall(err) do { \
    cudaError_t e = (err); \
    if (e != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", \
                __FILE__, __LINE__, cudaGetErrorString(e)); \
        exit(1); \
    } \
} while(0)

#define BLOCKS 128
#define DEBUG
#define GPU

__device__ int    d_num_particles, d_neq;
__device__ double d_eps_th;
int    h_num_particles;
double h_eps_th;

#ifdef GPU
const double NODE_C2 = 1e0 / 4, NODE_C3 = 3e0 / 8, NODE_C4 = 12e0 / 13;
const double NODE_C5 = 1e0,     NODE_C6 = 1e0 / 2;
#endif

__global__
void set_device_constants(const int n_p, const double eps_th)
{
    unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid == 0) {
        d_num_particles = n_p;
        d_neq           = 6 * n_p;
        d_eps_th        = eps_th;
    }
    __syncthreads();
}

__global__
void eval_rhs_gpu(const double t, const double *y, double *dydt)
{
    unsigned int ip  = blockIdx.x * blockDim.x + threadIdx.x;
    unsigned int tid = threadIdx.x;
    __shared__ double sh_x[BLOCKS], sh_y[BLOCKS], sh_z[BLOCKS];
    __shared__ double sh_ax[BLOCKS], sh_ay[BLOCKS], sh_az[BLOCKS];

    if (ip < d_num_particles) {
        int base_i = 6 * ip;
        dydt[base_i + 0] = y[base_i + 3];
        dydt[base_i + 1] = y[base_i + 4];
        dydt[base_i + 2] = y[base_i + 5];

        sh_x[tid]  = y[base_i + 0];
        sh_y[tid]  = y[base_i + 1];
        sh_z[tid]  = y[base_i + 2];
        sh_ax[tid] = 0;
        sh_ay[tid] = 0;
        sh_az[tid] = 0;

        for (int jp = 0; jp < d_num_particles; jp++) {
            int base_j = 6 * jp;
            double dx  = sh_x[tid] - y[base_j + 0];
            double dy  = sh_y[tid] - y[base_j + 1];
            double dz  = sh_z[tid] - y[base_j + 2];
            double rsq = dx * dx + dy * dy + dz * dz + 1e-99;
            double inv_r3_scaled = d_eps_th / (rsq * sqrt(rsq));
            sh_ax[tid] += dx * inv_r3_scaled;
            sh_ay[tid] += dy * inv_r3_scaled;
            sh_az[tid] += dz * inv_r3_scaled;
        }
        dydt[base_i + 3] = sh_ax[tid];
        dydt[base_i + 4] = sh_ay[tid];
        dydt[base_i + 5] = sh_az[tid];
    }
    __syncthreads();
}

void eval_rhs_cpu(const double t, const double *y, double *dydt)
{
    for (int ip = 0; ip < h_num_particles; ip++) {
        int base_i = 6 * ip;
        dydt[base_i + 0] = y[base_i + 3];
        dydt[base_i + 1] = y[base_i + 4];
        dydt[base_i + 2] = y[base_i + 5];

        double ax = 0, ay = 0, az = 0;
        for (int jp = 0; jp < h_num_particles; jp++) {
            int base_j = 6 * jp;
            double dx  = y[base_i + 0] - y[base_j + 0];
            double dy  = y[base_i + 1] - y[base_j + 1];
            double dz  = y[base_i + 2] - y[base_j + 2];
            double rsq = dx * dx + dy * dy + dz * dz + 1e-99;
            double inv_r3_scaled = h_eps_th / (rsq * sqrt(rsq));
            ax += dx * inv_r3_scaled;
            ay += dy * inv_r3_scaled;
            az += dz * inv_r3_scaled;
        }
        dydt[base_i + 3] = ax;
        dydt[base_i + 4] = ay;
        dydt[base_i + 5] = az;
    }
}

__global__
void rkf_stage1(const double h, const double *y0, double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double A21 = 1e0 / 4;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base6 = base0 + 6 * d_neq;
        for (int i = 0; i < 6; i++) {
            wk[base6 + i] = y0[base0 + i] + h * A21 * wk[base0 + i];
        }
    }
    __syncthreads();
}

__global__
void rkf_stage2(const double h, const double *y0, double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double A31 = 3e0 / 32, A32 = 9e0 / 32;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base1 = base0 + d_neq;
        const int base7 = base0 + 7 * d_neq;
        for (int i = 0; i < 6; i++) {
            wk[base7 + i] = y0[base0 + i]
                          + h * (A31 * wk[base0 + i] + A32 * wk[base1 + i]);
        }
    }
    __syncthreads();
}

__global__
void rkf_stage3(const double h, const double *y0, double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double A41 = 1932e0 / 2197, A42 = -7200e0 / 2197, A43 = 7296e0 / 2197;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base1 = base0 + d_neq;
        const int base2 = base1 + d_neq;
        const int base8 = base0 + 8 * d_neq;
        for (int i = 0; i < 6; i++) {
            wk[base8 + i] = y0[base0 + i]
                          + h * (A41 * wk[base0 + i]
                               + A42 * wk[base1 + i]
                               + A43 * wk[base2 + i]);
        }
    }
    __syncthreads();
}

__global__
void rkf_stage4(const double h, const double *y0, double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double A51 = 439e0 / 216, A52 = -8e0;
    const double A53 = 3680e0 / 513, A54 = -845e0 / 4104;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base1 = base0 + d_neq;
        const int base2 = base1 + d_neq;
        const int base3 = base2 + d_neq;
        const int base9 = base0 + 9 * d_neq;
        for (int i = 0; i < 6; i++) {
            wk[base9 + i] = y0[base0 + i]
                          + h * (A51 * wk[base0 + i]
                               + A52 * wk[base1 + i]
                               + A53 * wk[base2 + i]
                               + A54 * wk[base3 + i]);
        }
    }
    __syncthreads();
}

__global__
void rkf_stage5(const double h, const double *y0, double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double A61 = -8e0 / 27, A62 = 2e0, A63 = -3544e0 / 2565;
    const double A64 = 1859e0 / 4104, A65 = -11e0 / 40;
    if (ip < d_num_particles) {
        const int base0  = 6 * ip;
        const int base1  = base0 + d_neq;
        const int base2  = base1 + d_neq;
        const int base3  = base2 + d_neq;
        const int base4  = base3 + d_neq;
        const int base10 = base0 + 10 * d_neq;
        for (int i = 0; i < 6; i++) {
            wk[base10 + i] = y0[base0 + i]
                           + h * (A61 * wk[base0 + i]
                                + A62 * wk[base1 + i]
                                + A63 * wk[base2 + i]
                                + A64 * wk[base3 + i]
                                + A65 * wk[base4 + i]);
        }
    }
    __syncthreads();
}

__global__
void rkf_stage6(const double h, const double *y0, double *wk, double *yn)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double B1 = 16e0 / 135, B3 = 6656e0 / 12825;
    const double B4 = 28561e0 / 56430, B5 = -9e0 / 50, B6 = 2e0 / 55;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base1 = base0 + d_neq;
        const int base2 = base1 + d_neq;
        const int base3 = base2 + d_neq;
        const int base4 = base3 + d_neq;
        const int base5 = base4 + d_neq;
        for (int i = 0; i < 6; i++) {
            yn[base0 + i] = y0[base0 + i]
                          + h * (B1 * wk[base0 + i]
                               + B3 * wk[base2 + i]
                               + B4 * wk[base3 + i]
                               + B5 * wk[base4 + i]
                               + B6 * wk[base5 + i]);
        }
    }
    __syncthreads();
}

__global__
void rkf_err_est(const double h, double *err, const double *wk)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    const double E1 = 1e0 / 360, E3 = -128e0 / 4275;
    const double E4 = -2197e0 / 75240, E5 = 1e0 / 50, E6 = 2e0 / 55;
    if (ip < d_num_particles) {
        const int base0 = 6 * ip;
        const int base1 = base0 + d_neq;
        const int base2 = base1 + d_neq;
        const int base3 = base2 + d_neq;
        const int base4 = base3 + d_neq;
        const int base5 = base4 + d_neq;
        for (int i = 0; i < 6; i++) {
            err[base0 + i] = h * (E1 * wk[base0 + i]
                                + E3 * wk[base2 + i]
                                + E4 * wk[base3 + i]
                                + E5 * wk[base4 + i]
                                + E6 * wk[base5 + i]);
        }
    }
    __syncthreads();
}

__global__
void calc_richardson_err(const double *y_half, const double *y_full, double *est_err)
{
    unsigned int ip = blockIdx.x * blockDim.x + threadIdx.x;
    if (ip < d_num_particles) {
        const int base = 6 * ip;
        for (int i = 0; i < 6; i++) {
            int idx = base + i;
            est_err[idx] = (y_half[idx] - y_full[idx])
                         * 0.032258064516129032258064516129032;
        }
    }
    __syncthreads();
}

void rkf_step_cpu(const int eval_err_flag, const int neq, const double t, const double h,
                  double *y0, double *yn, double *err, double *wk)
{
    const double A21 = 1e0 / 4;
    const double A31 = 3e0 / 32,      A32 = 9e0 / 32;
    const double A41 = 1932e0 / 2197, A42 = -7200e0 / 2197, A43 = 7296e0 / 2197;
    const double A51 = 439e0 / 216,   A52 = -8e0,           A53 = 3680e0 / 513,  A54 = -845e0 / 4104;
    const double A61 = -8e0 / 27,     A62 = 2e0,            A63 = -3544e0 / 2565, A64 = 1859e0 / 4104, A65 = -11e0 / 40;
    const double B1  = 16e0 / 135,    B3  = 6656e0 / 12825, B4  = 28561e0 / 56430, B5 = -9e0 / 50, B6 = 2e0 / 55;
    const double E1  = 1e0 / 360,     E3  = -128e0 / 4275,  E4  = -2197e0 / 75240, E5 = 1e0 / 50,  E6 = 2e0 / 55;
    const double C2  = 1e0 / 4,       C3  = 3e0 / 8,        C4  = 12e0 / 13,       C5 = 1e0,       C6 = 1e0 / 2;

    eval_rhs_cpu(t, y0, wk);
    for (int i = 0; i < neq; i++) {
        wk[6 * neq + i] = y0[i] + h * A21 * wk[i];
    }

    eval_rhs_cpu(t + C2 * h, wk + 6 * neq, wk + neq);
    for (int i = 0; i < neq; i++) {
        wk[7 * neq + i] = y0[i] + h * (A31 * wk[i] + A32 * wk[neq + i]);
    }

    eval_rhs_cpu(t + C3 * h, wk + 7 * neq, wk + 2 * neq);
    for (int i = 0; i < neq; i++) {
        wk[8 * neq + i] = y0[i] + h * (A41 * wk[i]
                                     + A42 * wk[neq + i]
                                     + A43 * wk[2 * neq + i]);
    }

    eval_rhs_cpu(t + C4 * h, wk + 8 * neq, wk + 3 * neq);
    for (int i = 0; i < neq; i++) {
        wk[9 * neq + i] = y0[i] + h * (A51 * wk[i]
                                     + A52 * wk[neq + i]
                                     + A53 * wk[2 * neq + i]
                                     + A54 * wk[3 * neq + i]);
    }

    eval_rhs_cpu(t + C5 * h, wk + 9 * neq, wk + 4 * neq);
    for (int i = 0; i < neq; i++) {
        wk[10 * neq + i] = y0[i] + h * (A61 * wk[i]
                                      + A62 * wk[neq + i]
                                      + A63 * wk[2 * neq + i]
                                      + A64 * wk[3 * neq + i]
                                      + A65 * wk[4 * neq + i]);
    }

    eval_rhs_cpu(t + C6 * h, wk + 10 * neq, wk + 5 * neq);
    for (int i = 0; i < neq; i++) {
        yn[i] = y0[i] + h * (B1 * wk[i]
                           + B3 * wk[2 * neq + i]
                           + B4 * wk[3 * neq + i]
                           + B5 * wk[4 * neq + i]
                           + B6 * wk[5 * neq + i]);
    }

    if (eval_err_flag == 1) {
        for (int i = 0; i < neq; i++) {
            err[i] = h * (E1 * wk[i]
                        + E3 * wk[2 * neq + i]
                        + E4 * wk[3 * neq + i]
                        + E5 * wk[4 * neq + i]
                        + E6 * wk[5 * neq + i]);
        }
    }
}

void rkf_full_step_cpu(const int neq, const double t, const double h,
                       double *y0, double *yn, double *err, double *wk)
{
    int eval_err_flag = 1;
    rkf_step_cpu(eval_err_flag, neq, t, h, y0, yn, err, wk);
}

void rkf_half_steps_cpu(const int neq, const double t, const double h,
                        double *y0, double *yn, double *err, double *wk)
{
    double t_sub = t, h_sub = h / 2;
    int eval_err_flag = 0;
    rkf_step_cpu(eval_err_flag, neq, t_sub, h_sub, y0, yn, err, wk);
    t_sub = t_sub + h_sub;
    for (int i = 0; i < neq; i++) {
        y0[i] = yn[i];
    }
    rkf_step_cpu(eval_err_flag, neq, t_sub, h_sub, y0, yn, err, wk);
}

void   SetTimer(unsigned int *t);
double EndTimer(unsigned int *t);

/**
 * 6-stage, 5th-order Runge-Kutta-Fehlberg (RKF45) adaptive ODE integrator.
 *
 * Reference:
 *   E. Fehlberg, "Low-Order Classical Runge-Kutta Formulas with Stepsize
 *   Control and Their Application to Some Heat Transfer Problems,"
 *   NASA Technical Report R-315, July 1969.
 *
 * Parameters:
 *   neq       - Number of first-order ordinary differential equations.
 *   eps_th    - Dimensionless parameter determining the interaction strength.
 *   t0        - Initial independent variable (start time).
 *   tend      - Target independent variable (end time).
 *   y0        - Input state vector at t0 (size: neq).
 *   init_flag - Initialization / continuation control flag.
 *   rel_err   - Relative error tolerance.
 *   abs_err   - Absolute error tolerance.
 *   yn        - Output state vector at tend (size: neq).
 *   est_err   - Estimated local truncation error.
 *   n_eval    - Cumulative number of right-hand-side (force) evaluations.
 *   ier       - Status / error return code.
 *   step_size - Current adaptive integration step size.
 *   y_local0  - Workspace for local step initial state (size: neq).
 *   y_localn  - Workspace for local step updated state (size: neq).
 *   err_vec   - Workspace for component-wise error estimate (size: neq).
 *   work      - Workspace for RKF45 stage evaluations.
 */
extern "C" void rkf_c_
(
    const int neq, const double eps_th, double *t0, double *tend,
    double *y0, int *init_flag,
    const double *rel_err, const double *abs_err, double *yn,
    double *est_err, int *n_eval, int *ier,
    double *step_size, double *y_local0, double *y_localn,
    double *err_vec, double *work
)
{
    const double EPS_MIN  = 1e-15;
    const int    MAX_ITER = 10000;

    h_num_particles = neq / 6;
    h_eps_th        = eps_th;
    *n_eval         = 0;

    #ifdef DEBUG
        #ifdef GPU
            char diag_filename[20];
            sprintf(diag_filename, "../OUT/%07d.DIM", h_num_particles);
            FILE *fp = fopen(diag_filename, "w");
        #else
            FILE *fp = fopen("xyzuvw.cpu", "w");
        #endif
        fprintf(fp, "%24s%25s%25s%25s%25s%25s%25s\n",
                "time", "x", "y", "z", "u", "v", "w");
        fprintf(fp, "%24.16e%25.16e%25.16e%25.16e%25.16e%25.16e%25.16e\n",
                *t0, y0[0], y0[1], y0[2], y0[3], y0[4], y0[5]);
    #endif

    #ifdef GPU
    int num_grids = h_num_particles / BLOCKS;
    if (h_num_particles % BLOCKS != 0) num_grids += 1;

    const int vec_bytes  = neq * sizeof(double);
    const int work_bytes = 11 * vec_bytes;

    double *d_y0;       cutilSafeCall(cudaMalloc((void**)&d_y0,       vec_bytes));
    double *d_yn;       cutilSafeCall(cudaMalloc((void**)&d_yn,       vec_bytes));
    double *d_y_local0; cutilSafeCall(cudaMalloc((void**)&d_y_local0, vec_bytes));
    double *d_y_localn; cutilSafeCall(cudaMalloc((void**)&d_y_localn, vec_bytes));
    double *d_err_vec;  cutilSafeCall(cudaMalloc((void**)&d_err_vec,  vec_bytes));
    double *d_work;                   cudaMalloc((void**)&d_work,     work_bytes);

    printf("NDE=%d NEQ=%d NP=%d GRIDS=%d\n", *n_eval, neq, h_num_particles, num_grids);
    #endif

    set_device_constants<<<1, 1>>>(h_num_particles, h_eps_th);

    if (*init_flag == 1) {
        for (int i = 0; i < neq; i++) y_local0[i] = y0[i];

        #ifndef GPU
        eval_rhs_cpu(*t0, y_local0, work);
        #else
        cutilSafeCall(cudaMemcpy(d_y0,       y0,       vec_bytes, cudaMemcpyHostToDevice));
        cutilSafeCall(cudaMemcpy(d_y_local0, y_local0, vec_bytes, cudaMemcpyHostToDevice));
        // Store initial time derivatives in the first neq elements (vec_bytes) of d_work
        eval_rhs_gpu<<<num_grids, BLOCKS>>>(*t0, d_y_local0, d_work);
        cudaDeviceSynchronize();
        cudaMemcpy(work, d_work, vec_bytes, cudaMemcpyDeviceToHost);
        cudaDeviceSynchronize();
        #endif

        double min_tol_ratio = std::numeric_limits<double>::max();
        bool has_nonzero_deriv = false;
        for (int i = 0; i < neq; i++) {
            if (fabs(work[i]) > 0.0) {
                double tol = *rel_err * fabs(y_local0[i]) + *abs_err;
                min_tol_ratio = std::min(min_tol_ratio, fabs(tol / work[i]));
                has_nonzero_deriv = true;
            }
        }
        double h_min = EPS_MIN * (*tend - *t0);
        if (!has_nonzero_deriv) {
            *step_size = h_min;
        } else {
            *step_size = std::min((*tend - *t0) / 100e0, pow(min_tol_ratio, 0.2));
        }
        *init_flag = 2;
        *n_eval    = 1;
    }

    // Main adaptive time-stepping loop
    double t_curr = *t0;
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double h = *step_size;

        #ifndef GPU
        rkf_full_step_cpu(neq, t_curr, h, y_local0, y_localn, err_vec, work);
        #else
        {
            int eval_err_flag = 1;
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr,               d_y_local0,        d_work);           cudaDeviceSynchronize();
            rkf_stage1  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work);           cudaDeviceSynchronize();
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr + h * NODE_C2, d_work + neq * 6,  d_work + neq * 1); cudaDeviceSynchronize();
            rkf_stage2  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work);           cudaDeviceSynchronize();
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr + h * NODE_C3, d_work + neq * 7,  d_work + neq * 2); cudaDeviceSynchronize();
            rkf_stage3  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work);           cudaDeviceSynchronize();
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr + h * NODE_C4, d_work + neq * 8,  d_work + neq * 3); cudaDeviceSynchronize();
            rkf_stage4  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work);           cudaDeviceSynchronize();
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr + h * NODE_C5, d_work + neq * 9,  d_work + neq * 4); cudaDeviceSynchronize();
            rkf_stage5  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work);           cudaDeviceSynchronize();
            eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_curr + h * NODE_C6, d_work + neq * 10, d_work + neq * 5); cudaDeviceSynchronize();
            rkf_stage6  <<<num_grids, BLOCKS>>>(h,                    d_y_local0,        d_work, d_y_localn); cudaDeviceSynchronize();
            if (eval_err_flag == 1) {
                rkf_err_est<<<num_grids, BLOCKS>>>(h, d_err_vec, d_work);
            }
            cudaDeviceSynchronize();
        }
        cudaMemcpy(y_localn, d_y_localn, vec_bytes,  cudaMemcpyDeviceToHost);
        cudaMemcpy(err_vec,  d_err_vec,  vec_bytes,  cudaMemcpyDeviceToHost);
        cudaMemcpy(work,     d_work,     work_bytes, cudaMemcpyDeviceToHost);
        #endif

        *n_eval += 6;
        double err_ratio = 0;
        for (int i = 0; i < neq; i++) {
            double tol_scale = *rel_err * (fabs(y_local0[i]) + fabs(y_localn[i])) / 2 + *abs_err;
            if (tol_scale == 0) {
                printf("(SUBR -RKF) TROUBLE(INAPPROPRIATE ERROR TOLERANCE)\n");
                *ier = 20000;
                cudaFree(d_y0); cudaFree(d_yn); cudaFree(d_y_local0);
                cudaFree(d_y_localn); cudaFree(d_err_vec); cudaFree(d_work);
                exit(0);
            } else {
                err_ratio = std::max(err_ratio, fabs(err_vec[i]) / tol_scale);
            }
        }

        if (err_ratio > 1) {
            if (err_ratio >= 59049) {
                *step_size *= 0.1;
            } else {
                *step_size *= 0.9 / pow(err_ratio, 0.2);
            }
            if (*step_size <= EPS_MIN) {
                printf("(SUBR -RKF) TROUBLE(TOO SMALL STEP SIZE) H %25.16e ITER %d\n", *step_size, iter);
                *ier = 30000;
                cudaFree(d_y0); cudaFree(d_yn); cudaFree(d_y_local0);
                cudaFree(d_y_localn); cudaFree(d_err_vec); cudaFree(d_work);
                exit(0);
            }
        } else if (t_curr + *step_size < *tend) {
            h = *step_size;
            #ifndef GPU
            rkf_half_steps_cpu(neq, t_curr, h, y0, yn, err_vec, work);
            #else
            {
                double t_sub = t_curr, h_sub = *step_size / 2;
                {
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    rkf_stage1  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C2, d_work + neq * 6,  d_work + neq);     cudaDeviceSynchronize();
                    rkf_stage2  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C3, d_work + neq * 7,  d_work + neq * 2); cudaDeviceSynchronize();
                    rkf_stage3  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C4, d_work + neq * 8,  d_work + neq * 3); cudaDeviceSynchronize();
                    rkf_stage4  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C5, d_work + neq * 9,  d_work + neq * 4); cudaDeviceSynchronize();
                    rkf_stage5  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C6, d_work + neq * 10, d_work + neq * 5); cudaDeviceSynchronize();
                    rkf_stage6  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work, d_yn);     cudaDeviceSynchronize();
                }
                cudaMemcpy(d_y0, d_yn, vec_bytes, cudaMemcpyDeviceToDevice);
                cudaMemcpy(yn,   d_yn, vec_bytes, cudaMemcpyDeviceToHost);
                cudaMemcpy(d_y0, yn,   vec_bytes, cudaMemcpyHostToDevice);
                cudaMemcpy(work, d_work, work_bytes, cudaMemcpyDeviceToHost);

                t_sub += h_sub;
                for (int i = 0; i < neq; i++) { y0[i] = yn[i]; }
                cudaMemcpy(d_y0, d_yn, vec_bytes, cudaMemcpyDeviceToDevice);
                {
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    rkf_stage1  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C2, d_work + neq * 6,  d_work + neq);     cudaDeviceSynchronize();
                    rkf_stage2  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C3, d_work + neq * 7,  d_work + neq * 2); cudaDeviceSynchronize();
                    rkf_stage3  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C4, d_work + neq * 8,  d_work + neq * 3); cudaDeviceSynchronize();
                    rkf_stage4  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C5, d_work + neq * 9,  d_work + neq * 4); cudaDeviceSynchronize();
                    rkf_stage5  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work);           cudaDeviceSynchronize();
                    eval_rhs_gpu<<<num_grids, BLOCKS>>>(t_sub + h_sub * NODE_C6, d_work + neq * 10, d_work + neq * 5); cudaDeviceSynchronize();
                    rkf_stage6  <<<num_grids, BLOCKS>>>(h_sub,                 d_y0,              d_work, d_yn);     cudaDeviceSynchronize();
                }
                cudaMemcpy(y0,   d_y0, vec_bytes,  cudaMemcpyDeviceToHost);
                cudaMemcpy(yn,   d_yn, vec_bytes,  cudaMemcpyDeviceToHost);
                cudaMemcpy(work, d_work, work_bytes, cudaMemcpyDeviceToHost);
            }
            #endif

            *n_eval += 18;

            for (int i = 0; i < neq; i++) est_err[i] = (y_localn[i] - yn[i]) / 31;

            *t0 = *tend;
            for (int i = 0; i < neq; i++) {
                y_local0[i] = y_localn[i];
                y0[i]       = yn[i];
            }
            #ifdef GPU
            cudaFree(d_y0); cudaFree(d_yn); cudaFree(d_y_local0);
            cudaFree(d_y_localn); cudaFree(d_err_vec); cudaFree(d_work);
            #endif
            #ifdef DEBUG
            fprintf(fp, "%24.16e%25.16e%25.16e%25.16e%25.16e%25.16e%25.16e\n",
                    *t0, y0[0], y0[1], y0[2], y0[3], y0[4], y0[5]);
            #endif
            printf("\nNP=%d ITER=%d NDE=%d\n", h_num_particles, iter, *n_eval);
            return;
        }

        #ifdef GPU
        cudaMemcpy(d_yn,       yn,       vec_bytes,  cudaMemcpyHostToDevice);
        cudaMemcpy(d_y0,       y0,       vec_bytes,  cudaMemcpyHostToDevice);
        cudaMemcpy(d_y_local0, y_local0, vec_bytes,  cudaMemcpyHostToDevice);
        cudaMemcpy(d_y_localn, y_localn, vec_bytes,  cudaMemcpyHostToDevice);
        cudaMemcpy(d_work,     work,     work_bytes, cudaMemcpyHostToDevice);
        #endif
    }

    printf("(SUBR -RKF) TROUBLE(TOO MANY ITERATIONS/ ITER =%d)\n", MAX_ITER);
    *ier = 10000;
    cudaFree(d_y0); cudaFree(d_yn); cudaFree(d_y_local0);
    cudaFree(d_y_localn); cudaFree(d_err_vec); cudaFree(d_work);
    exit(0);
}
