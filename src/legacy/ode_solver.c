/* =============================================================================
 * ode_solver.c
 *
 * Interactive simulator for LTI state-space systems:
 *
 *      x_dot = A*x + B*u(t)        (state equation)
 *      y     = C*x + D*u(t)        (output equation)
 *
 * u(t) is a user-defined piecewise-linear signal given as a breakpoint table.
 *
 * OVERALL STRUCTURE OF THIS FILE
 * ------------------------------
 *   1. Constants and data types
 *   2. Linear algebra helpers       (Gaussian elimination)
 *   3. System model                 (signal evaluation, ODE right-hand side,
 *                                    output equation)
 *   4. Newton-Raphson               (one generic routine, reused by every
 *                                    implicit solver via residual callbacks)
 *   5. Explicit solver steps        (forward Euler, RK2, RK3, RK4, RK5, AB4)
 *   6. Implicit solver steps        (backward Euler, trapezoidal, TR-BDF2,
 *                                    Radau IIA, Gear/BDF2, ABM
 *                                    predictor-corrector, implicit
 *                                    extrapolation)
 *   7. Simulation driver            (one loop shared by all solvers: logging,
 *                                    live plotting, stop handling)
 *   8. INPUT ROUTINES               (bracket-matrix parser, prompts)
 *   9. OUTPUT ROUTINES              (GUI plot window with STOP button,
 *                                    console summary)
 *  10. main                         (batch loop: input -> solve -> plot,
 *                                    with optional hold/overlay of previous
 *                                    runs on the same axes)
 *
 * Every solver is its own function with the common signature `step_func_t`:
 * it advances the state by exactly one time step. The driver does not know
 * which method it is running - it just calls the step function repeatedly.
 *
 * Build:  gcc -std=c99 ode_solver.c -o ode_solver.exe -lgdi32 -luser32 -lm
 * ===========================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <windows.h>

/* =============================================================================
 * 1. CONSTANTS AND DATA TYPES
 * ===========================================================================*/

#define MAX_N 10                 /* max number of states                      */
#define MAX_M 5                  /* max number of inputs                      */
#define MAX_P 5                  /* max number of outputs                     */
#define MAX_SIG_ROWS 100         /* max breakpoints in the input signal table */
#define MAX_NEWTON_DIM (2*MAX_N) /* Radau IIA solves 2 stages simultaneously  */
#define MAX_LINE 1024            /* console input line buffer                 */
#define MAX_FHIST 3              /* f-history depth for multistep methods     */

/* The LTI system: matrices stored row-major with the ACTUAL dimensions as
 * stride, e.g. A[i*n + j]. */
typedef struct {
    int n, m, p;                 /* states, inputs, outputs                   */
    double A[MAX_N * MAX_N];
    double B[MAX_N * MAX_M];
    double C[MAX_P * MAX_N];
    double D[MAX_P * MAX_M];
} StateSpaceSystem;

/* Piecewise-linear input signal. Row k of the user table is
 * [ t_k, u1_k, ..., um_k ]. Between breakpoints the value is linearly
 * interpolated; outside the table range the first/last row is held. */
typedef struct {
    int rows;                    /* number of breakpoints                     */
    int m;                       /* number of input channels                  */
    double t[MAX_SIG_ROWS];      /* breakpoint times (ascending)              */
    double v[MAX_SIG_ROWS][MAX_M];
} Signal;

/* Everything a solver step needs, bundled so all step functions share one
 * signature. Multistep methods keep their history here between calls. */
typedef struct {
    const StateSpaceSystem *sys;
    const Signal *usig;
    double dt;                   /* fixed step size                           */
    double newton_tol;           /* Newton-Raphson convergence tolerance      */
    int newton_max_iter;         /* Newton-Raphson iteration cap              */
    int step_index;              /* 0 for the first step, then 1, 2, ...      */

    /* multistep history:
     * fhist[0] = f(t_{n-1}, x_{n-1}), fhist[1] = f_{n-2}, fhist[2] = f_{n-3} */
    double fhist[MAX_FHIST][MAX_N];
    int hist_count;              /* how many history entries are valid        */
    double xprev[MAX_N];         /* x_{n-1}, used by Gear/BDF2                */
} SolverState;

/* One integration step: given (t_n, x_n) produce x_{n+1}. */
typedef void (*step_func_t)(SolverState *st, double t, const double *x,
                             double *x_next);

/* Residual callback for the generic Newton-Raphson: fill r = R(z), dim-long. */
typedef void (*residual_func_t)(const double *z, double *r, int dim, void *ctx);

/* =============================================================================
 * 2. LINEAR ALGEBRA HELPERS
 * ===========================================================================*/

/* Solve the dense linear system M*dx = rhs (dim x dim, row-major) by Gaussian
 * elimination with partial pivoting. Used only inside Newton-Raphson.
 * Returns 0 on success, -1 if the matrix is (numerically) singular. */
static int solve_linear_system(const double *M, const double *rhs, int dim,
                                double *dx) {
    double a[MAX_NEWTON_DIM][MAX_NEWTON_DIM + 1];

    /* build augmented matrix [M | rhs] */
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) a[i][j] = M[i * dim + j];
        a[i][dim] = rhs[i];
    }

    /* forward elimination with row pivoting */
    for (int k = 0; k < dim; k++) {
        int piv = k;
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < dim; i++)
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        if (best < 1e-14) return -1;              /* singular */
        if (piv != k)
            for (int j = 0; j <= dim; j++) {
                double tmp = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = tmp;
            }
        for (int i = k + 1; i < dim; i++) {
            double f = a[i][k] / a[k][k];
            for (int j = k; j <= dim; j++) a[i][j] -= f * a[k][j];
        }
    }

    /* back substitution */
    for (int i = dim - 1; i >= 0; i--) {
        double sum = a[i][dim];
        for (int j = i + 1; j < dim; j++) sum -= a[i][j] * dx[j];
        dx[i] = sum / a[i][i];
    }
    return 0;
}

/* =============================================================================
 * 3. SYSTEM MODEL
 * ===========================================================================*/

/* Evaluate u(t) from the breakpoint table: hold first/last value outside the
 * table, linear interpolation inside. */
static void signal_eval(const Signal *sig, double t, double *u) {
    int last = sig->rows - 1;

    if (t <= sig->t[0]) {                          /* before first breakpoint */
        for (int j = 0; j < sig->m; j++) u[j] = sig->v[0][j];
        return;
    }
    if (t >= sig->t[last]) {                       /* after last breakpoint   */
        for (int j = 0; j < sig->m; j++) u[j] = sig->v[last][j];
        return;
    }

    /* find segment k such that t[k] <= t < t[k+1], then interpolate */
    for (int k = 0; k < last; k++) {
        if (t >= sig->t[k] && t < sig->t[k + 1]) {
            double span = sig->t[k + 1] - sig->t[k];
            double frac = (span > 1e-300) ? (t - sig->t[k]) / span : 1.0;
            for (int j = 0; j < sig->m; j++)
                u[j] = sig->v[k][j] + frac * (sig->v[k + 1][j] - sig->v[k][j]);
            return;
        }
    }
}

/* ODE right-hand side: x_dot = f(t, x) = A*x + B*u(t). */
static void ode_rhs(const StateSpaceSystem *sys, const Signal *usig, double t,
                     const double *x, double *x_dot) {
    double u[MAX_M];
    signal_eval(usig, t, u);
    for (int i = 0; i < sys->n; i++) {
        double sum = 0.0;
        for (int j = 0; j < sys->n; j++) sum += sys->A[i * sys->n + j] * x[j];
        for (int j = 0; j < sys->m; j++) sum += sys->B[i * sys->m + j] * u[j];
        x_dot[i] = sum;
    }
}

/* Output equation: y = C*x + D*u(t). */
static void compute_output(const StateSpaceSystem *sys, const Signal *usig,
                            double t, const double *x, double *y) {
    double u[MAX_M];
    signal_eval(usig, t, u);
    for (int i = 0; i < sys->p; i++) {
        double sum = 0.0;
        for (int j = 0; j < sys->n; j++) sum += sys->C[i * sys->n + j] * x[j];
        for (int j = 0; j < sys->m; j++) sum += sys->D[i * sys->m + j] * u[j];
        y[i] = sum;
    }
}

/* =============================================================================
 * 4. NEWTON-RAPHSON (generic, reusable)
 *
 * Solves R(z) = 0 for z (dim unknowns). The residual R is supplied as a
 * callback, so ANY implicit method can use this one routine: each method
 * merely defines its own residual. The Jacobian dR/dz is approximated by
 * forward finite differences and the linear update solved by Gaussian
 * elimination.
 *
 * z holds the initial guess on entry and the solution on exit.
 * Returns 0 if the step-size convergence test passed, 1 if the iteration cap
 * was reached (caller may still use the last iterate).
 * ===========================================================================*/
static int newton_raphson(residual_func_t residual, void *ctx, int dim,
                           double *z, double tol, int max_iter) {
    double r0[MAX_NEWTON_DIM], rp[MAX_NEWTON_DIM];
    double J[MAX_NEWTON_DIM * MAX_NEWTON_DIM];
    double neg_r[MAX_NEWTON_DIM], dz[MAX_NEWTON_DIM];
    double h = 1e-7;                    /* finite-difference perturbation */

    for (int iter = 0; iter < max_iter; iter++) {
        residual(z, r0, dim, ctx);

        /* numerical Jacobian, one column per perturbed unknown */
        for (int k = 0; k < dim; k++) {
            double saved = z[k];
            z[k] = saved + h;
            residual(z, rp, dim, ctx);
            z[k] = saved;
            for (int i = 0; i < dim; i++)
                J[i * dim + k] = (rp[i] - r0[i]) / h;
        }

        /* Newton update: J * dz = -R(z) */
        for (int i = 0; i < dim; i++) neg_r[i] = -r0[i];
        if (solve_linear_system(J, neg_r, dim, dz) != 0)
            return 1;                   /* singular Jacobian - give up */

        double step_norm = 0.0;
        for (int i = 0; i < dim; i++) {
            z[i] += dz[i];
            step_norm += dz[i] * dz[i];
        }
        if (sqrt(step_norm) < tol) return 0;      /* converged */
    }
    return 1;                                     /* not converged */
}

/* -----------------------------------------------------------------------------
 * Single-stage implicit solve helper.
 *
 * Almost every implicit one-step formula in this file can be written as
 *
 *        z = base + coef * f(t_eval, z)
 *
 * (backward Euler, trapezoidal, both TR-BDF2 stages, BDF2, the
 * Adams-Moulton corrector...). This helper packages that equation as a
 * residual and hands it to newton_raphson. Radau IIA is the only method that
 * needs its own residual (two coupled stages).
 * ---------------------------------------------------------------------------*/
typedef struct {
    SolverState *st;
    double t_eval;               /* time at which f is evaluated              */
    double coef;                 /* multiplier of f in the formula            */
    double base[MAX_N];          /* everything that does not depend on z      */
} ImplicitStageCtx;

static void implicit_stage_residual(const double *z, double *r, int dim,
                                     void *vctx) {
    ImplicitStageCtx *c = (ImplicitStageCtx *)vctx;
    double f[MAX_N];
    ode_rhs(c->st->sys, c->st->usig, c->t_eval, z, f);
    for (int i = 0; i < dim; i++)
        r[i] = z[i] - c->base[i] - c->coef * f[i];
}

/* Solve z = base + coef*f(t_eval, z); z carries guess in / solution out. */
static void solve_implicit_stage(SolverState *st, double t_eval, double coef,
                                  const double *base, double *z) {
    ImplicitStageCtx ctx;
    ctx.st = st;
    ctx.t_eval = t_eval;
    ctx.coef = coef;
    memcpy(ctx.base, base, (size_t)st->sys->n * sizeof(double));

    if (newton_raphson(implicit_stage_residual, &ctx, st->sys->n, z,
                        st->newton_tol, st->newton_max_iter) != 0) {
        static int warned = 0;
        if (!warned) {
            printf("warning: Newton-Raphson hit the iteration cap; "
                   "results may be inaccurate (further warnings suppressed)\n");
            warned = 1;
        }
    }
}

/* =============================================================================
 * 5. EXPLICIT SOLVER STEPS
 *
 * Each function advances (t, x) -> x_next over one step h = st->dt by
 * evaluating f = ode_rhs at one or more points. No equation solving needed.
 * ===========================================================================*/

/* Forward Euler, order 1:  x_{n+1} = x_n + h*f(t_n, x_n). */
static void step_forward_euler(SolverState *st, double t, const double *x,
                                double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f);
    for (int i = 0; i < n; i++) x_next[i] = x[i] + h * f[i];
}

/* RK2 (Heun / explicit trapezoid), order 2:
 *   k1 = f(t, x),  k2 = f(t+h, x + h*k1),  x_{n+1} = x + h/2*(k1 + k2). */
static void step_rk2(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, k1[MAX_N], k2[MAX_N], xt[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * k1[i];
    ode_rhs(st->sys, st->usig, t + h, xt, k2);

    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + h * 0.5 * (k1[i] + k2[i]);
}

/* RK3 (Kutta's third-order method):
 *   k1 = f(t, x)
 *   k2 = f(t+h/2, x + h/2*k1)
 *   k3 = f(t+h,   x - h*k1 + 2h*k2)
 *   x_{n+1} = x + h/6*(k1 + 4*k2 + k3). */
static void step_rk3(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, k1[MAX_N], k2[MAX_N], k3[MAX_N], xt[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + 0.5 * h * k1[i];
    ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k2);
    for (int i = 0; i < n; i++) xt[i] = x[i] - h * k1[i] + 2.0 * h * k2[i];
    ode_rhs(st->sys, st->usig, t + h, xt, k3);

    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + h / 6.0 * (k1[i] + 4.0 * k2[i] + k3[i]);
}

/* RK4 (classic Runge-Kutta), order 4:
 *   k1 = f(t, x)               k2 = f(t+h/2, x + h/2*k1)
 *   k3 = f(t+h/2, x + h/2*k2)  k4 = f(t+h, x + h*k3)
 *   x_{n+1} = x + h/6*(k1 + 2k2 + 2k3 + k4). */
static void step_rk4(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, k1[MAX_N], k2[MAX_N], k3[MAX_N], k4[MAX_N], xt[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + 0.5 * h * k1[i];
    ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k2);
    for (int i = 0; i < n; i++) xt[i] = x[i] + 0.5 * h * k2[i];
    ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k3);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * k3[i];
    ode_rhs(st->sys, st->usig, t + h, xt, k4);

    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + h / 6.0 *
                    (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

/* RK5 (Butcher's fifth-order method, 6 stages):
 *   k1 = f(t, x)
 *   k2 = f(t+h/4,  x + h/4*k1)
 *   k3 = f(t+h/4,  x + h/8*k1 + h/8*k2)
 *   k4 = f(t+h/2,  x - h/2*k2 + h*k3)
 *   k5 = f(t+3h/4, x + 3h/16*k1 + 9h/16*k4)
 *   k6 = f(t+h,    x + h/7*(-3k1 + 2k2 + 12k3 - 12k4 + 8k5))
 *   x_{n+1} = x + h/90*(7k1 + 32k3 + 12k4 + 32k5 + 7k6). */
static void step_rk5(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt;
    double k1[MAX_N], k2[MAX_N], k3[MAX_N], k4[MAX_N], k5[MAX_N], k6[MAX_N];
    double xt[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * 0.25 * k1[i];
    ode_rhs(st->sys, st->usig, t + 0.25 * h, xt, k2);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * (0.125 * k1[i] + 0.125 * k2[i]);
    ode_rhs(st->sys, st->usig, t + 0.25 * h, xt, k3);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * (-0.5 * k2[i] + k3[i]);
    ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k4);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * (3.0 / 16.0 * k1[i] + 9.0 / 16.0 * k4[i]);
    ode_rhs(st->sys, st->usig, t + 0.75 * h, xt, k5);
    for (int i = 0; i < n; i++)
        xt[i] = x[i] + h / 7.0 * (-3.0 * k1[i] + 2.0 * k2[i] + 12.0 * k3[i]
                                   - 12.0 * k4[i] + 8.0 * k5[i]);
    ode_rhs(st->sys, st->usig, t + h, xt, k6);

    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + h / 90.0 * (7.0 * k1[i] + 32.0 * k3[i]
                     + 12.0 * k4[i] + 32.0 * k5[i] + 7.0 * k6[i]);
}

/* Push f_n onto the multistep history stack (newest first). */
static void push_f_history(SolverState *st, const double *f_n) {
    int n = st->sys->n;
    for (int k = MAX_FHIST - 1; k > 0; k--)
        memcpy(st->fhist[k], st->fhist[k - 1], (size_t)n * sizeof(double));
    memcpy(st->fhist[0], f_n, (size_t)n * sizeof(double));
    if (st->hist_count < MAX_FHIST) st->hist_count++;
}

/* Adams-Bashforth 4 (explicit multistep), order 4:
 *   x_{n+1} = x_n + h/24*(55 f_n - 59 f_{n-1} + 37 f_{n-2} - 9 f_{n-3})
 * The first 3 steps have no history yet, so they are taken with RK4
 * ("self-starting"), while the f-history is being filled. */
static void step_ab4(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, f_n);    /* f_n is needed either way */

    if (st->hist_count < MAX_FHIST) {
        step_rk4(st, t, x, x_next);           /* startup phase */
    } else {
        for (int i = 0; i < n; i++)
            x_next[i] = x[i] + h / 24.0 *
                        (55.0 * f_n[i] - 59.0 * st->fhist[0][i]
                         + 37.0 * st->fhist[1][i] - 9.0 * st->fhist[2][i]);
    }
    push_f_history(st, f_n);
}

/* =============================================================================
 * 6. IMPLICIT SOLVER STEPS
 *
 * These all require solving a nonlinear equation for the new state, done via
 * the shared newton_raphson (through solve_implicit_stage, except Radau IIA
 * which has two coupled stages and brings its own residual).
 * ===========================================================================*/

/* Backward Euler, order 1, L-stable:
 *   x_{n+1} = x_n + h*f(t_{n+1}, x_{n+1})
 * i.e. z = base + coef*f with base = x_n, coef = h. Guess: z = x_n. */
static void step_backward_euler(SolverState *st, double t, const double *x,
                                 double *x_next) {
    int n = st->sys->n;
    memcpy(x_next, x, (size_t)n * sizeof(double));       /* initial guess */
    solve_implicit_stage(st, t + st->dt, st->dt, x, x_next);
}

/* Trapezoidal rule (Crank-Nicolson), order 2, A-stable:
 *   x_{n+1} = x_n + h/2*( f(t_n, x_n) + f(t_{n+1}, x_{n+1}) )
 * base = x_n + h/2*f_n (known), coef = h/2. */
static void step_trapezoidal(SolverState *st, double t, const double *x,
                              double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N], base[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, f_n);
    for (int i = 0; i < n; i++) base[i] = x[i] + 0.5 * h * f_n[i];

    memcpy(x_next, x, (size_t)n * sizeof(double));       /* initial guess */
    solve_implicit_stage(st, t + h, 0.5 * h, base, x_next);
}

/* TR-BDF2 (trapezoidal / backward-difference composite), order 2, L-stable.
 * With gamma = 2 - sqrt(2):
 *   Stage 1 (trapezoidal over [t, t+gamma*h]):
 *       x_g = x_n + gamma*h/2*( f(t_n, x_n) + f(t_g, x_g) )
 *   Stage 2 (BDF2 over the whole step, using x_n and x_g):
 *       x_{n+1} = 1/(g(2-g)) * x_g - (1-g)^2/(g(2-g)) * x_n
 *                 + (1-g)/(2-g) * h * f(t_{n+1}, x_{n+1})              */
static void step_trbdf2(SolverState *st, double t, const double *x,
                         double *x_next) {
    int n = st->sys->n;
    double h = st->dt;
    double g = 2.0 - sqrt(2.0);
    double f_n[MAX_N], base[MAX_N], xg[MAX_N];

    /* --- stage 1: trapezoidal to the intermediate time t + g*h --- */
    ode_rhs(st->sys, st->usig, t, x, f_n);
    for (int i = 0; i < n; i++) base[i] = x[i] + 0.5 * g * h * f_n[i];
    memcpy(xg, x, (size_t)n * sizeof(double));           /* initial guess */
    solve_implicit_stage(st, t + g * h, 0.5 * g * h, base, xg);

    /* --- stage 2: BDF2 over [t, t+h] using x_n and the stage value x_g --- */
    double c_g = 1.0 / (g * (2.0 - g));
    double c_n = (1.0 - g) * (1.0 - g) / (g * (2.0 - g));
    double coef = (1.0 - g) / (2.0 - g) * h;
    for (int i = 0; i < n; i++) base[i] = c_g * xg[i] - c_n * x[i];

    memcpy(x_next, xg, (size_t)n * sizeof(double));      /* guess: stage value */
    solve_implicit_stage(st, t + h, coef, base, x_next);
}

/* ------------------------- Radau IIA (2-stage) ------------------------------
 * Fully implicit Runge-Kutta, order 3, L-stable. Butcher tableau:
 *      c1 = 1/3 :  a11 = 5/12   a12 = -1/12
 *      c2 = 1   :  a21 = 3/4    a22 =  1/4
 * Stage equations (X1, X2 are the stage STATES, solved simultaneously):
 *      X_i = x_n + h * sum_j a_ij * f(t_n + c_j*h, X_j)
 * Because c2 = 1 and (b1,b2) equals the last tableau row, the method is
 * "stiffly accurate": x_{n+1} = X2 directly.
 * The unknown vector for Newton is z = [X1; X2] (2n entries). */
static const double RADAU_A[2][2] = {
    { 5.0 / 12.0, -1.0 / 12.0 },
    { 3.0 / 4.0,   1.0 / 4.0  }
};
static const double RADAU_C[2] = { 1.0 / 3.0, 1.0 };

typedef struct {
    SolverState *st;
    double t_n;
    double x_n[MAX_N];
} RadauCtx;

static void radau_residual(const double *z, double *r, int dim, void *vctx) {
    RadauCtx *c = (RadauCtx *)vctx;
    int n = c->st->sys->n;
    double h = c->st->dt;
    double f[2][MAX_N];

    (void)dim;   /* dim == 2n by construction */

    for (int s = 0; s < 2; s++)
        ode_rhs(c->st->sys, c->st->usig, c->t_n + RADAU_C[s] * h, &z[s * n], f[s]);

    for (int s = 0; s < 2; s++)
        for (int k = 0; k < n; k++)
            r[s * n + k] = z[s * n + k] - c->x_n[k]
                           - h * (RADAU_A[s][0] * f[0][k] + RADAU_A[s][1] * f[1][k]);
}

static void step_radau2a(SolverState *st, double t, const double *x,
                          double *x_next) {
    int n = st->sys->n;
    double z[2 * MAX_N];
    RadauCtx ctx;

    ctx.st = st;
    ctx.t_n = t;
    memcpy(ctx.x_n, x, (size_t)n * sizeof(double));

    /* initial guess: both stages start from x_n */
    memcpy(&z[0], x, (size_t)n * sizeof(double));
    memcpy(&z[n], x, (size_t)n * sizeof(double));

    if (newton_raphson(radau_residual, &ctx, 2 * n, z,
                        st->newton_tol, st->newton_max_iter) != 0) {
        static int warned = 0;
        if (!warned) {
            printf("warning: Radau IIA Newton iteration hit the cap "
                   "(further warnings suppressed)\n");
            warned = 1;
        }
    }
    memcpy(x_next, &z[n], (size_t)n * sizeof(double));   /* x_{n+1} = X2 */
}

/* Gear's method (BDF2), order 2, stiffly stable:
 *   x_{n+1} = (4*x_n - x_{n-1})/3 + (2h/3)*f(t_{n+1}, x_{n+1})
 * Needs x_{n-1}: the very first step is taken with backward Euler, and
 * st->xprev keeps the previous state between calls. */
static void step_gear_bdf2(SolverState *st, double t, const double *x,
                            double *x_next) {
    int n = st->sys->n;
    double h = st->dt, base[MAX_N];

    if (st->step_index == 0) {
        step_backward_euler(st, t, x, x_next);           /* startup step */
    } else {
        for (int i = 0; i < n; i++)
            base[i] = (4.0 * x[i] - st->xprev[i]) / 3.0;
        memcpy(x_next, x, (size_t)n * sizeof(double));   /* initial guess */
        solve_implicit_stage(st, t + h, 2.0 * h / 3.0, base, x_next);
    }
    memcpy(st->xprev, x, (size_t)n * sizeof(double));    /* remember x_n */
}

/* Adams-Bashforth-Moulton predictor-corrector, order 4:
 *   predictor (AB4, explicit):
 *     x* = x_n + h/24*(55 f_n - 59 f_{n-1} + 37 f_{n-2} - 9 f_{n-3})
 *   corrector (AM4, implicit - solved with Newton, predictor as guess):
 *     x_{n+1} = x_n + h/24*(9 f(t_{n+1},x_{n+1}) + 19 f_n - 5 f_{n-1} + f_{n-2})
 * Like AB4 the first 3 steps use RK4 while the history fills up. */
static void step_abm4(SolverState *st, double t, const double *x,
                       double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N], base[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, f_n);

    if (st->hist_count < MAX_FHIST) {
        step_rk4(st, t, x, x_next);                      /* startup phase */
    } else {
        /* predictor: AB4 gives the Newton initial guess */
        for (int i = 0; i < n; i++)
            x_next[i] = x[i] + h / 24.0 *
                        (55.0 * f_n[i] - 59.0 * st->fhist[0][i]
                         + 37.0 * st->fhist[1][i] - 9.0 * st->fhist[2][i]);

        /* corrector: base = known part of AM4, coef = 9h/24 on f(t+h, z) */
        for (int i = 0; i < n; i++)
            base[i] = x[i] + h / 24.0 *
                      (19.0 * f_n[i] - 5.0 * st->fhist[0][i] + st->fhist[1][i]);
        solve_implicit_stage(st, t + h, 9.0 * h / 24.0, base, x_next);
    }
    push_f_history(st, f_n);
}

/* Implicit extrapolation (Richardson-extrapolated backward Euler), order 2:
 *   xa      = one backward-Euler step of size h
 *   xb      = two backward-Euler steps of size h/2
 *   x_{n+1} = 2*xb - xa      (eliminates the O(h) error term)
 * Three Newton solves per step; retains the strong damping of implicit
 * Euler while gaining one order of accuracy. */
static void step_impl_extrapolation(SolverState *st, double t, const double *x,
                                     double *x_next) {
    int n = st->sys->n;
    double h = st->dt;
    double xa[MAX_N], xm[MAX_N], xb[MAX_N];

    /* one full backward-Euler step */
    memcpy(xa, x, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + h, h, x, xa);

    /* two half backward-Euler steps */
    memcpy(xm, x, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + 0.5 * h, 0.5 * h, x, xm);
    memcpy(xb, xm, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + h, 0.5 * h, xm, xb);

    /* Richardson combination */
    for (int i = 0; i < n; i++)
        x_next[i] = 2.0 * xb[i] - xa[i];
}

/* =============================================================================
 * Solver registry: menu text + step function + whether Newton settings are
 * needed. The driver and the menu are both generated from this table.
 * ===========================================================================*/
typedef struct {
    const char *name;
    step_func_t fn;
    int implicit;                /* 1 -> ask for Newton tol / max iterations */
} SolverEntry;

static const SolverEntry SOLVER_TABLE[] = {
    { "Forward Euler            (explicit, order 1)", step_forward_euler,     0 },
    { "RK2 - Heun               (explicit, order 2)", step_rk2,               0 },
    { "RK3 - Kutta              (explicit, order 3)", step_rk3,               0 },
    { "RK4 - classic            (explicit, order 4)", step_rk4,               0 },
    { "RK5 - Butcher            (explicit, order 5)", step_rk5,               0 },
    { "Adams-Bashforth 4        (explicit, order 4)", step_ab4,               0 },
    { "Backward Euler           (implicit, order 1)", step_backward_euler,    1 },
    { "Trapezoidal              (implicit, order 2)", step_trapezoidal,       1 },
    { "TR-BDF2                  (implicit, order 2)", step_trbdf2,            1 },
    { "Radau IIA 2-stage        (implicit, order 3)", step_radau2a,           1 },
    { "Gear - BDF2              (implicit, order 2)", step_gear_bdf2,         1 },
    { "Adams-Bashforth-Moulton  (pred.-corr., order 4)", step_abm4,           1 },
    { "Implicit extrapolation   (extrap. bwd Euler, order 2)", step_impl_extrapolation, 1 },
};
#define NUM_SOLVERS ((int)(sizeof(SOLVER_TABLE) / sizeof(SOLVER_TABLE[0])))

/* =============================================================================
 * 9a. OUTPUT ROUTINE - GUI plot window (Win32 / GDI)
 *
 * A plain Win32 window that draws all output channels y1..yp as colored
 * polylines, double-buffered to avoid flicker. A STOP button (child control)
 * lets the user abort a running simulation: pressing it sets
 * g_stop_requested, which the simulation driver polls every step.
 * Declared before the driver (section 7) because the driver calls into it.
 * ===========================================================================*/

#define IDC_STOP_BUTTON 101

static const double *g_time_log = NULL;   /* data currently on screen        */
static const double *g_y_log = NULL;
static int g_num_samples = 0;
static int g_p = 0;
static double g_sim_time = 1.0;           /* fixed x-axis range [0, sim_time]*/

static volatile int g_stop_requested = 0; /* set by the STOP button          */
static volatile int g_window_closed = 0;  /* set when the window is closed   */
static HWND g_hwnd = NULL;
static HWND g_stop_btn = NULL;

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

/* "Held" runs: finished simulations the user chose to keep on screen so the
 * next run is overlaid on the same axes. The held list OWNS its log arrays
 * (they are freed when the plot is cleared or the program exits). */
#define MAX_HELD_RUNS 8
typedef struct {
    double *time_log;
    double *y_log;
    int num_samples;
    int p;
    double sim_time;
} HeldRun;

static HeldRun g_held[MAX_HELD_RUNS];
static int g_held_count = 0;

/* Draw the polylines + legend entries for ONE run (held or live).
 * color_base offsets the palette so successive overlaid runs get different
 * colors; run_no is the number shown in the legend ("r2 y1" = run 2,
 * output 1). legend_row tracks the next free legend line across runs. */
static void draw_curves(HDC hdc, int ml, int mt, int pw, int ph, int w, int mr,
                         double y_min, double y_max, double t1,
                         const double *t, const double *ylog, int ns, int p,
                         int color_base, int run_no, int *legend_row) {
    char buf[32];
    if (ns < 2) return;

    for (int i = 0; i < p; i++) {
        COLORREF color = PLOT_PALETTE[(color_base + i) % PLOT_PALETTE_N];
        HPEN pen = CreatePen(PS_SOLID, 2, color);
        HPEN prev = (HPEN)SelectObject(hdc, pen);

        for (int s = 0; s < ns; s++) {
            int x_px = ml + (int)(t[s] / t1 * pw);
            int y_px = mt + (int)((y_max - ylog[s * p + i]) / (y_max - y_min) * ph);
            if (s == 0) MoveToEx(hdc, x_px, y_px, NULL);
            else LineTo(hdc, x_px, y_px);
        }
        SelectObject(hdc, prev);
        DeleteObject(pen);

        /* legend entry, stacked below the STOP button in the right margin */
        int ly = 60 + (*legend_row) * 18;
        (*legend_row)++;
        HPEN lpen = CreatePen(PS_SOLID, 3, color);
        HPEN lprev = (HPEN)SelectObject(hdc, lpen);
        MoveToEx(hdc, w - mr + 10, ly + 6, NULL);
        LineTo(hdc, w - mr + 30, ly + 6);
        SelectObject(hdc, lprev);
        DeleteObject(lpen);

        snprintf(buf, sizeof(buf), "r%d y%d", run_no, i + 1);
        TextOutA(hdc, w - mr + 34, ly, buf, (int)strlen(buf));
    }
}

/* Render axes, all held runs and the live run into the device context.
 * Axis limits are computed over EVERYTHING on screen so overlays share one
 * consistent scale. */
static void draw_plot(HDC hdc, int w, int h) {
    int margin_left = 70, margin_right = 110, margin_top = 20, margin_bottom = 35;
    int plot_w = w - margin_left - margin_right;
    int plot_h = h - margin_top - margin_bottom;
    if (plot_w <= 0 || plot_h <= 0) return;

    int have_live = (g_y_log != NULL && g_num_samples >= 2);
    if (!have_live && g_held_count == 0) return;

    /* vertical auto-scale across all held runs plus the live run */
    double y_min = 0.0, y_max = 0.0;
    int first = 1;
    for (int r = 0; r < g_held_count; r++)
        for (int s = 0; s < g_held[r].num_samples; s++)
            for (int i = 0; i < g_held[r].p; i++) {
                double v = g_held[r].y_log[s * g_held[r].p + i];
                if (first) { y_min = y_max = v; first = 0; }
                if (v < y_min) y_min = v;
                if (v > y_max) y_max = v;
            }
    if (have_live)
        for (int s = 0; s < g_num_samples; s++)
            for (int i = 0; i < g_p; i++) {
                double v = g_y_log[s * g_p + i];
                if (first) { y_min = y_max = v; first = 0; }
                if (v < y_min) y_min = v;
                if (v > y_max) y_max = v;
            }
    if (first) return;
    if (fabs(y_max - y_min) < 1e-12) { y_max += 1.0; y_min -= 1.0; }

    double t1 = (g_sim_time > 0.0) ? g_sim_time : 1.0;

    /* axes */
    HPEN axis_pen = CreatePen(PS_SOLID, 1, RGB(0, 0, 0));
    HPEN old_pen = (HPEN)SelectObject(hdc, axis_pen);
    MoveToEx(hdc, margin_left, margin_top, NULL);
    LineTo(hdc, margin_left, margin_top + plot_h);
    LineTo(hdc, margin_left + plot_w, margin_top + plot_h);
    SelectObject(hdc, old_pen);
    DeleteObject(axis_pen);

    /* axis labels */
    char buf[64];
    SetBkMode(hdc, TRANSPARENT);
    snprintf(buf, sizeof(buf), "%.4g", y_max);
    TextOutA(hdc, 2, margin_top - 6, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", y_min);
    TextOutA(hdc, 2, margin_top + plot_h - 8, buf, (int)strlen(buf));
    TextOutA(hdc, margin_left - 4, margin_top + plot_h + 8, "0", 1);
    snprintf(buf, sizeof(buf), "%.4g s", t1);
    TextOutA(hdc, margin_left + plot_w - 40, margin_top + plot_h + 8,
             buf, (int)strlen(buf));

    /* held runs first (r1, r2, ...), the live run drawn on top */
    int legend_row = 0;
    for (int r = 0; r < g_held_count; r++)
        draw_curves(hdc, margin_left, margin_top, plot_w, plot_h, w, margin_right,
                    y_min, y_max, t1, g_held[r].time_log, g_held[r].y_log,
                    g_held[r].num_samples, g_held[r].p, r, r + 1, &legend_row);
    if (have_live)
        draw_curves(hdc, margin_left, margin_top, plot_w, plot_h, w, margin_right,
                    y_min, y_max, t1, g_time_log, g_y_log,
                    g_num_samples, g_p, g_held_count, g_held_count + 1,
                    &legend_row);
}

/* Window procedure: double-buffered painting, STOP button, close handling. */
static LRESULT CALLBACK plot_wnd_proc(HWND hwnd, UINT msg, WPARAM wp,
                                       LPARAM lp) {
    switch (msg) {
    case WM_COMMAND:
        if (LOWORD(wp) == IDC_STOP_BUTTON) g_stop_requested = 1;
        return 0;

    case WM_SIZE:
        /* keep the STOP button pinned to the top-right corner */
        if (g_stop_btn)
            MoveWindow(g_stop_btn, LOWORD(lp) - 95, 10, 85, 32, TRUE);
        InvalidateRect(hwnd, NULL, FALSE);
        return 0;

    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC hdc = BeginPaint(hwnd, &ps);
        RECT rc; GetClientRect(hwnd, &rc);
        int w = rc.right - rc.left, h = rc.bottom - rc.top;

        /* draw into an off-screen bitmap, then blit (no flicker) */
        HDC mem = CreateCompatibleDC(hdc);
        HBITMAP bmp = CreateCompatibleBitmap(hdc, w, h);
        HBITMAP old_bmp = (HBITMAP)SelectObject(mem, bmp);

        FillRect(mem, &rc, (HBRUSH)GetStockObject(WHITE_BRUSH));
        draw_plot(mem, w, h);
        BitBlt(hdc, 0, 0, w, h, mem, 0, 0, SRCCOPY);

        SelectObject(mem, old_bmp);
        DeleteObject(bmp);
        DeleteDC(mem);
        EndPaint(hwnd, &ps);
        return 0;
    }

    case WM_DESTROY:
        g_window_closed = 1;
        PostQuitMessage(0);
        return 0;
    }
    return DefWindowProc(hwnd, msg, wp, lp);
}

/* Create and show the plot window together with its STOP button. */
static void create_plot_window(double sim_time) {
    g_sim_time = sim_time;

    WNDCLASSA wc = {0};
    wc.lpfnWndProc = plot_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "OdeSolverPlotWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_WINDOW + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName, "ODE Solver - Live Plot",
                              WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                              CW_USEDEFAULT, CW_USEDEFAULT, 900, 600,
                              NULL, NULL, wc.hInstance, NULL);

    g_stop_btn = CreateWindowExA(0, "BUTTON", "STOP",
                                  WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
                                  900 - 95, 10, 85, 32,
                                  g_hwnd, (HMENU)(INT_PTR)IDC_STOP_BUTTON,
                                  wc.hInstance, NULL);

    ShowWindow(g_hwnd, SW_SHOW);
    UpdateWindow(g_hwnd);
}

/* Drain pending window messages without blocking, so the window stays
 * responsive (button clicks, moving, closing) while the solver runs. */
static void pump_messages_nonblocking(void) {
    MSG msg;
    while (PeekMessage(&msg, NULL, 0, 0, PM_REMOVE)) {
        if (msg.message == WM_QUIT) { g_window_closed = 1; return; }
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }
}

/* Point the GUI at the freshest data and force an immediate repaint. */
static void redraw_gui(const double *time_log, const double *y_log,
                        int num_samples, int p) {
    if (g_window_closed) return;
    g_time_log = time_log;
    g_y_log = y_log;
    g_num_samples = num_samples;
    g_p = p;
    InvalidateRect(g_hwnd, NULL, FALSE);
    UpdateWindow(g_hwnd);
    pump_messages_nonblocking();
}

/* Move the just-finished run onto the held list so the next run overlays it.
 * Takes OWNERSHIP of the log arrays; they are freed by clear_held_runs().
 * If the list is full the oldest run is dropped to make room. */
static void hold_current_run(double *time_log, double *y_log, int num_samples,
                              int p, double sim_time) {
    if (g_held_count == MAX_HELD_RUNS) {
        printf("note: hold limit (%d) reached - oldest held run dropped\n",
               MAX_HELD_RUNS);
        free(g_held[0].time_log);
        free(g_held[0].y_log);
        memmove(&g_held[0], &g_held[1],
                (size_t)(MAX_HELD_RUNS - 1) * sizeof(HeldRun));
        g_held_count--;
    }
    g_held[g_held_count].time_log = time_log;
    g_held[g_held_count].y_log = y_log;
    g_held[g_held_count].num_samples = num_samples;
    g_held[g_held_count].p = p;
    g_held[g_held_count].sim_time = sim_time;
    g_held_count++;
}

/* Free every held run (used when the user clears the plot and at exit). */
static void clear_held_runs(void) {
    for (int r = 0; r < g_held_count; r++) {
        free(g_held[r].time_log);
        free(g_held[r].y_log);
    }
    g_held_count = 0;
}

/* Shared x-axis range: the longest end time among held runs and the run
 * about to start, so overlaid curves line up on the same time axis. */
static double plot_time_axis(double sim_time) {
    double t = sim_time;
    for (int r = 0; r < g_held_count; r++)
        if (g_held[r].sim_time > t) t = g_held[r].sim_time;
    return t;
}

/* =============================================================================
 * 7. SIMULATION DRIVER
 *
 * One loop shared by every solver:
 *   - log t and y = C*x + D*u(t) for the current sample,
 *   - keep the GUI responsive and honor the STOP button / window close,
 *   - periodically push the curves to the plot window,
 *   - call the chosen step function to advance the state.
 * Returns 0 if the run completed, 1 if it was stopped early. num_samples
 * receives the number of samples actually logged.
 * ===========================================================================*/
static int run_simulation(step_func_t step, SolverState *st, const double *x0,
                           double sim_time, double dt,
                           double *time_log, double *y_log, int *num_samples) {
    int n = st->sys->n, p = st->sys->p;
    double x[MAX_N], x_next[MAX_N], y[MAX_P];
    memcpy(x, x0, (size_t)n * sizeof(double));

    int steps = (int)(sim_time / dt);
    int redraw_every = steps / 100;          /* ~100 GUI updates per run */
    if (redraw_every < 1) redraw_every = 1;

    int logged = 0, stopped = 0;

    for (int i = 0; i <= steps; i++) {
        double t = i * dt;

        /* --- log this sample --- */
        time_log[i] = t;
        compute_output(st->sys, st->usig, t, x, y);
        for (int j = 0; j < p; j++) y_log[i * p + j] = y[j];
        logged = i + 1;

        /* --- GUI housekeeping: stay responsive, honor STOP --- */
        pump_messages_nonblocking();
        if (g_stop_requested || g_window_closed) { stopped = 1; break; }

        if (i % redraw_every == 0 || i == steps) {
            redraw_gui(time_log, y_log, logged, p);
            Sleep(10);                       /* slow down just enough to see it */
        }

        /* --- advance the state --- */
        if (i < steps) {
            step(st, t, x, x_next);
            memcpy(x, x_next, (size_t)n * sizeof(double));
            st->step_index++;
        }
    }

    /* final repaint with everything that was computed */
    redraw_gui(time_log, y_log, logged, p);

    *num_samples = logged;
    return stopped;
}

/* =============================================================================
 * 8. INPUT ROUTINES
 *
 * All console input is line-based (fgets), then parsed. Matrices are typed
 * on ONE line in bracket form:
 *      [ r1c1, r1c2 ; r2c1, r2c2 ]
 * Columns are separated by ',' (spaces also accepted), rows by ';'.
 * Every routine re-prompts until it gets valid input.
 * ===========================================================================*/

/* Read one line from stdin, stripping the trailing newline. */
static int read_line(char *buf, int size) {
    if (!fgets(buf, size, stdin)) return -1;
    buf[strcspn(buf, "\r\n")] = '\0';
    return 0;
}

/* Prompt for an integer in [min, max]; repeat until valid. */
static int read_int_bounded(const char *prompt, int min, int max) {
    char line[MAX_LINE];
    int v;
    for (;;) {
        printf("%s", prompt);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);
        if (sscanf(line, "%d", &v) == 1 && v >= min && v <= max) return v;
        printf("  please enter an integer between %d and %d\n", min, max);
    }
}

/* Prompt for a strictly positive real number; repeat until valid. */
static double read_double_positive(const char *prompt) {
    char line[MAX_LINE];
    double v;
    for (;;) {
        printf("%s", prompt);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);
        if (sscanf(line, "%lf", &v) == 1 && v > 0.0) return v;
        printf("  please enter a positive number\n");
    }
}

/* Prompt for a yes/no answer; accepts anything starting with y/Y or n/N. */
static int read_yes_no(const char *prompt) {
    char line[MAX_LINE];
    for (;;) {
        printf("%s (y/n): ", prompt);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);
        if (line[0] == 'y' || line[0] == 'Y') return 1;
        if (line[0] == 'n' || line[0] == 'N') return 0;
        printf("  please answer y or n\n");
    }
}

/* Parse a bracket matrix string "[a,b;c,d]" into 'out' (row-major).
 * ',' and whitespace both act as column separators; ';' separates rows.
 * Returns 0 on success and fills rows_out/cols_out; -1 on any format error
 * (missing brackets, ragged rows, junk characters, too many elements). */
static int parse_bracket_matrix(const char *line, double *out, int max_elems,
                                 int *rows_out, int *cols_out) {
    const char *open = strchr(line, '[');
    const char *close = strrchr(line, ']');
    if (!open || !close || close <= open) return -1;

    /* work on a copy of the text between the brackets */
    char work[MAX_LINE];
    size_t len = (size_t)(close - open - 1);
    if (len >= sizeof(work)) return -1;
    memcpy(work, open + 1, len);
    work[len] = '\0';

    int rows = 0, cols = -1, total = 0;
    char *row_str = work;
    while (row_str) {
        char *semi = strchr(row_str, ';');
        if (semi) *semi = '\0';

        /* parse all numbers in this row */
        int c = 0;
        char *ptr = row_str;
        for (;;) {
            while (*ptr == ' ' || *ptr == '\t' || *ptr == ',') ptr++;
            if (*ptr == '\0') break;
            char *end;
            double v = strtod(ptr, &end);
            if (end == ptr) return -1;            /* not a number */
            if (total >= max_elems) return -1;    /* too much data */
            out[total++] = v;
            c++;
            ptr = end;
        }

        if (c > 0) {                              /* ignore empty rows */
            if (cols < 0) cols = c;
            else if (c != cols) return -1;        /* ragged row */
            rows++;
        }
        row_str = semi ? semi + 1 : NULL;
    }

    if (rows == 0 || cols <= 0) return -1;
    *rows_out = rows;
    *cols_out = cols;
    return 0;
}

/* Prompt for a matrix of an EXACT size in bracket form; repeat until the
 * user supplies something that parses AND has the right dimensions. */
static void read_matrix_bracket(const char *name, double *dest,
                                 int want_rows, int want_cols) {
    char line[MAX_LINE];
    double tmp[MAX_SIG_ROWS * (MAX_M + 1)];
    int rows, cols;

    for (;;) {
        printf("Enter %s (%d x %d), e.g. [1,2;3,4] : ", name, want_rows, want_cols);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);
        if (parse_bracket_matrix(line, tmp, (int)(sizeof(tmp) / sizeof(tmp[0])),
                                  &rows, &cols) == 0
            && rows == want_rows && cols == want_cols) {
            memcpy(dest, tmp, (size_t)(rows * cols) * sizeof(double));
            return;
        }
        printf("  invalid: expected a %d x %d matrix like [a,b;c,d]\n",
               want_rows, want_cols);
    }
}

/* Prompt for the initial state vector: any bracket shape with exactly n
 * entries is accepted ([1;2] and [1,2] are both fine). */
static void read_state_vector(double *x0, int n) {
    char line[MAX_LINE];
    double tmp[MAX_SIG_ROWS * (MAX_M + 1)];
    int rows, cols;

    for (;;) {
        printf("Enter initial state x0 (%d values), e.g. [0;0] : ", n);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);
        if (parse_bracket_matrix(line, tmp, (int)(sizeof(tmp) / sizeof(tmp[0])),
                                  &rows, &cols) == 0 && rows * cols == n) {
            memcpy(x0, tmp, (size_t)n * sizeof(double));
            return;
        }
        printf("  invalid: expected exactly %d numbers, e.g. [0;0]\n", n);
    }
}

/* Prompt for the piecewise input-signal table. Each row is
 * [ time, u1, ..., um ], so the table must have m+1 columns. Values are
 * linearly interpolated between rows and held constant outside the range,
 * e.g. [0,0; 1,0; 1.001,1] is (approximately) a unit step at t = 1 s.
 * Breakpoint times must be non-decreasing. */
static void read_signal(Signal *sig, int m) {
    char line[MAX_LINE];
    double tmp[MAX_SIG_ROWS * (MAX_M + 1)];
    int rows, cols;

    printf("\nInput signal u(t): piecewise table, one row per breakpoint\n"
           "  [ t, u1%s ; t, u1%s ; ... ]  - linear interpolation between rows,\n"
           "  first/last row held outside. Example step at t=1: [0,0; 1,0; 1.001,1]\n",
           (m > 1) ? ",...,um" : "", (m > 1) ? ",...,um" : "");

    for (;;) {
        printf("Enter u table (%d columns per row): ", m + 1);
        fflush(stdout);
        if (read_line(line, sizeof(line)) != 0) exit(1);

        if (parse_bracket_matrix(line, tmp, (int)(sizeof(tmp) / sizeof(tmp[0])),
                                  &rows, &cols) != 0
            || cols != m + 1 || rows < 1 || rows > MAX_SIG_ROWS) {
            printf("  invalid: each row needs %d values (time + %d input(s)), "
                   "max %d rows\n", m + 1, m, MAX_SIG_ROWS);
            continue;
        }

        /* check that the time column is non-decreasing */
        int ok = 1;
        for (int r = 1; r < rows; r++)
            if (tmp[r * cols] < tmp[(r - 1) * cols]) { ok = 0; break; }
        if (!ok) {
            printf("  invalid: breakpoint times must be non-decreasing\n");
            continue;
        }

        /* store into the Signal struct */
        sig->rows = rows;
        sig->m = m;
        for (int r = 0; r < rows; r++) {
            sig->t[r] = tmp[r * cols];
            for (int j = 0; j < m; j++) sig->v[r][j] = tmp[r * cols + 1 + j];
        }
        return;
    }
}

/* =============================================================================
 * 9b. OUTPUT ROUTINE - console summary
 * ===========================================================================*/

/* Print a short text summary of the finished (or stopped) run. */
static void print_final_summary(const double *time_log, const double *y_log,
                                 int num_samples, int p, int stopped) {
    printf("\n=== Simulation %s ===\n", stopped ? "STOPPED by user" : "complete");
    printf("samples logged : %d\n", num_samples);
    if (num_samples > 0) {
        int last = num_samples - 1;
        printf("final time     : %.6g s\n", time_log[last]);
        for (int i = 0; i < p; i++)
            printf("final y%-2d     : %.6g\n", i + 1, y_log[last * p + i]);
    }
}

/* =============================================================================
 * 10. MAIN - batch loop
 *
 *     input system -> choose solver + parameters -> run (live plot) ->
 *     summary -> "run another?" -> "hold curves or clear?" ->
 *     "re-enter system?" -> repeat.
 *
 * Held curves stay on the axes so consecutive runs (e.g. two solvers on the
 * same system, or two step sizes) can be compared visually. The legend
 * labels curves as r<run> y<output>, numbered in the order they were held.
 * ===========================================================================*/

/* Gather the full system definition from the console: dimensions, the four
 * state-space matrices, the initial state and the piecewise input signal. */
static void input_system(StateSpaceSystem *sys, Signal *usig, double *x0) {
    sys->n = read_int_bounded("Number of states  n (1-10): ", 1, MAX_N);
    sys->m = read_int_bounded("Number of inputs  m (1-5) : ", 1, MAX_M);
    sys->p = read_int_bounded("Number of outputs p (1-5) : ", 1, MAX_P);

    read_matrix_bracket("A", sys->A, sys->n, sys->n);
    read_matrix_bracket("B", sys->B, sys->n, sys->m);
    read_matrix_bracket("C", sys->C, sys->p, sys->n);
    read_matrix_bracket("D", sys->D, sys->p, sys->m);

    read_state_vector(x0, sys->n);
    read_signal(usig, sys->m);
}

int main(void) {
    StateSpaceSystem sys;
    Signal usig;
    double x0[MAX_N];
    int need_system_input = 1;   /* first batch must define a system        */
    int window_created = 0;

    printf("=== LTI state-space simulator ===\n");
    printf("    x_dot = A*x + B*u(t),   y = C*x + D*u(t)\n");
    printf("Matrix format: single line, [ and ] around, ',' between columns,\n"
           "';' between rows. Example 2x2: [0,1;-2,-3]\n\n");

    for (;;) {
        /* ---------- input phase ---------- */
        if (need_system_input) {
            input_system(&sys, &usig, x0);
            need_system_input = 0;
        }

        printf("\n=== Solver selection ===\n");
        for (int i = 0; i < NUM_SOLVERS; i++)
            printf("  %2d) %s\n", i + 1, SOLVER_TABLE[i].name);
        int choice = read_int_bounded("Solver choice: ", 1, NUM_SOLVERS) - 1;
        const SolverEntry *solver = &SOLVER_TABLE[choice];

        double sim_time = read_double_positive("Simulation time [s]: ");
        double dt = read_double_positive("Step time dt [s]   : ");

        double tol = 1e-8;
        int max_iter = 50;
        if (solver->implicit) {
            tol = read_double_positive("Newton-Raphson tolerance (e.g. 1e-8): ");
            max_iter = read_int_bounded("Newton-Raphson max iterations (1-1000): ",
                                         1, 1000);
        }

        /* ---------- allocate logs for this run ---------- */
        int num_samples = (int)(sim_time / dt) + 1;
        double *time_log = malloc((size_t)num_samples * sizeof(double));
        double *y_log = malloc((size_t)num_samples * sys.p * sizeof(double));
        if (!time_log || !y_log) {
            printf("error: out of memory (%d samples) - use a larger dt\n",
                   num_samples);
            free(time_log);
            free(y_log);
            continue;                        /* back to the input phase */
        }

        /* ---------- GUI: (re)create if needed, arm the STOP button ---------- */
        if (!window_created || g_window_closed) {
            g_window_closed = 0;
            create_plot_window(sim_time);
            window_created = 1;
        }
        g_stop_requested = 0;
        EnableWindow(g_stop_btn, TRUE);
        g_sim_time = plot_time_axis(sim_time);
        g_time_log = NULL;                   /* no stale live curve on screen */
        g_y_log = NULL;
        g_num_samples = 0;

        /* ---------- run the simulation ---------- */
        SolverState st;
        memset(&st, 0, sizeof(st));
        st.sys = &sys;
        st.usig = &usig;
        st.dt = dt;
        st.newton_tol = tol;
        st.newton_max_iter = max_iter;

        printf("\nRunning '%s'... use the STOP button in the plot window to abort.\n",
               solver->name);
        int stopped = run_simulation(solver->fn, &st, x0, sim_time, dt,
                                      time_log, y_log, &num_samples);

        print_final_summary(time_log, y_log, num_samples, sys.p, stopped);
        if (!g_window_closed) EnableWindow(g_stop_btn, FALSE);

        /* ---------- next-batch dialogue ---------- */
        if (!read_yes_no("\nRun another simulation?")) {
            /* done: keep the final plot up until the window is closed */
            if (!g_window_closed) {
                printf("Close the plot window to exit.\n");
                MSG msg;
                while (!g_window_closed && GetMessage(&msg, NULL, 0, 0)) {
                    TranslateMessage(&msg);
                    DispatchMessage(&msg);
                }
            }
            free(time_log);
            free(y_log);
            break;
        }

        if (read_yes_no("Hold these curves on the plot (overlay next run)?")) {
            /* log arrays now belong to the held list */
            hold_current_run(time_log, y_log, num_samples, sys.p, sim_time);
        } else {
            /* wipe everything off the plot before the next run */
            free(time_log);
            free(y_log);
            clear_held_runs();
            g_time_log = NULL;
            g_y_log = NULL;
            g_num_samples = 0;
            if (!g_window_closed) {
                InvalidateRect(g_hwnd, NULL, FALSE);
                UpdateWindow(g_hwnd);
            }
        }

        if (read_yes_no("Re-enter system matrices, x0 and input signal?"))
            need_system_input = 1;
    }

    clear_held_runs();
    return 0;
}
