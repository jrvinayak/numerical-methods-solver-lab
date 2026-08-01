/* =============================================================================
 * ode_gui.c
 *
 * GUI simulator for LTI state-space systems:
 *
 *      x_dot = A*x + B*u(t)          y = C*x + D*u(t)
 *
 * The whole interaction happens in ONE window:
 *   - left control panel : text boxes for A, B, C, D, x0 and the piecewise
 *                          input table u; a drop-down for solver selection;
 *                          text boxes for the solver settings; HOLD checkbox;
 *                          RUN / STOP / CLEAR buttons; a status line.
 *   - right plot panel   : live curves of all outputs, overlaying previous
 *                          runs that were "held".
 *
 * CALLBACK ARCHITECTURE
 * ---------------------
 * main() only builds the window and runs the message loop. Everything else
 * is wired through callbacks dispatched by the window procedure:
 *
 *      WM_COMMAND(RUN)   -> cb_run()    : INPUT callback chain
 *                                         (cb_collect_inputs -> parse text
 *                                          boxes into system + settings),
 *                                         then the selected SOLVER callback
 *                                         (function pointer from the solver
 *                                          registry) via a driver, then the
 *                                         OUTPUT callbacks.
 *      WM_COMMAND(STOP)  -> cb_stop()   : raises the stop flag polled by the
 *                                         drivers each step.
 *      WM_COMMAND(CLEAR) -> cb_clear()  : wipes live + held curves.
 *      WM_PAINT          -> cb_paint()  : OUTPUT callback - draws the plot.
 *      status text                      : OUTPUT callback - cb_status().
 *
 * SOLVER ORGANISATION
 * -------------------
 * Two families, both exposed as function pointers in SOLVER_TABLE:
 *   - FIXED-STEP  (step_func_t)     : forward Euler, RK2, RK3, RK4, RK5,
 *                                     AB4, backward Euler, trapezoidal,
 *                                     TR-BDF2, Radau IIA, Gear/BDF2, ABM4,
 *                                     Milne-Simpson pred-corr,
 *                                     implicit extrapolation.
 *   - ADAPTIVE    (adaptive_step_t) : ode45 (Dormand-Prince 4(5)),
 *                                     ode23 (Bogacki-Shampine 2(3)),
 *                                     ode23t (adaptive trapezoidal with
 *                                     backward-Euler error estimate).
 * Adaptive solvers pick their own step size from the rel/abs tolerance
 * boxes; the "dt" box provides their INITIAL step.
 *
 * All implicit formulas funnel into ONE reusable newton_raphson() through
 * residual callbacks.
 *
 * FILE LAYOUT
 * -----------
 *   1. Constants, types, globals
 *   2. Linear algebra              (Gaussian elimination)
 *   3. System model                (signal interpolation, RHS, output eq.)
 *   4. Newton-Raphson + implicit stage helpers
 *   5. Fixed-step solvers
 *   6. Adaptive solvers with error control
 *   7. Solver registry             (name + function pointer + flags)
 *   8. Run logging                 (growable time/output arrays)
 *   9. Plot state & GUI redraw plumbing
 *  10. Simulation drivers          (fixed & adaptive loops)
 *  11. OUTPUT callbacks            (cb_paint, cb_status)
 *  12. INPUT callbacks             (text-box parsing -> system/settings)
 *  13. Button callbacks            (cb_run, cb_stop, cb_clear)
 *  14. Window procedure + control creation + main
 *
 * Build:  gcc -std=c99 ode_gui.c -o ode_gui.exe -lgdi32 -luser32 -lm
 * ===========================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <windows.h>

/* =============================================================================
 * 1. CONSTANTS, TYPES, GLOBALS
 * ===========================================================================*/

#define MAX_N 10                  /* max states                              */
#define MAX_M 5                   /* max inputs                              */
#define MAX_P 5                   /* max outputs                             */
#define MAX_SIG_ROWS 100          /* max breakpoints in the u(t) table       */
#define MAX_NEWTON_DIM (2*MAX_N)  /* Radau IIA solves 2 stages at once       */
#define MAX_LINE 2048             /* text-box content buffer                 */
#define MAX_FHIST 3               /* f-history depth for multistep methods   */
#define MAX_HELD_RUNS 8           /* how many finished runs can be overlaid  */
#define MAX_SAMPLES 2000000       /* hard cap on logged samples per run      */

#define PANEL_W 360               /* width of the control panel [px]         */

/* control IDs */
#define IDC_EDIT_A       201
#define IDC_EDIT_B       202
#define IDC_EDIT_C       203
#define IDC_EDIT_D       204
#define IDC_EDIT_X0      205
#define IDC_EDIT_U       206
#define IDC_COMBO_SOLVER 207
#define IDC_EDIT_TSIM    208
#define IDC_EDIT_DT      209
#define IDC_EDIT_NTOL    210
#define IDC_EDIT_NITER   211
#define IDC_EDIT_RTOL    212
#define IDC_EDIT_ATOL    213
#define IDC_CHECK_HOLD   214
#define IDC_BTN_RUN      215
#define IDC_BTN_STOP     216
#define IDC_BTN_CLEAR    217
#define IDC_STATUS       218

/* ----- model types ----- */

typedef struct {                  /* LTI system, matrices row-major          */
    int n, m, p;
    double A[MAX_N * MAX_N];
    double B[MAX_N * MAX_M];
    double C[MAX_P * MAX_N];
    double D[MAX_P * MAX_M];
} StateSpaceSystem;

typedef struct {                  /* piecewise-linear input signal           */
    int rows, m;
    double t[MAX_SIG_ROWS];
    double v[MAX_SIG_ROWS][MAX_M];
} Signal;

/* everything a solver needs; multistep history lives here between calls    */
typedef struct {
    const StateSpaceSystem *sys;
    const Signal *usig;
    double dt;                    /* fixed step size                         */
    double newton_tol;
    int newton_max_iter;
    int step_index;

    /* adaptive-solver settings */
    double rtol, atol;            /* error-control tolerances                */
    double h_min, h_max;          /* step-size clamps                        */

    /* multistep history: fhist[0]=f_{n-1}, [1]=f_{n-2}, [2]=f_{n-3}         */
    double fhist[MAX_FHIST][MAX_N];
    int hist_count;
    double xprev[MAX_N];          /* x_{n-1} for Gear/BDF2                   */

    /* state history for Milne-Simpson: xhist[0]=x_{n-1} ... [2]=x_{n-3}     */
    double xhist[MAX_FHIST][MAX_N];
    int xhist_count;
} SolverState;

/* fixed-step solver: advance one step of size st->dt                        */
typedef void (*step_func_t)(SolverState *st, double t, const double *x,
                             double *x_next);

/* adaptive solver: take ONE ACCEPTED step. h_try = suggested size,
 * h_cap = do-not-exceed (end of simulation). Reports the size actually
 * used and a suggestion for the next step.                                  */
typedef void (*adaptive_step_t)(SolverState *st, double t, const double *x,
                                 double h_try, double h_cap,
                                 double *x_next, double *h_used,
                                 double *h_next);

/* Newton residual callback */
typedef void (*residual_func_t)(const double *z, double *r, int dim, void *ctx);

/* ----- GUI / plot globals ----- */

static HWND g_hwnd = NULL;
static HWND g_ctl[32];            /* control handles indexed by (ID - 200)   */
#define CTL(id) g_ctl[(id) - 200]

static volatile int g_stop_requested = 0;
static volatile int g_window_closed = 0;
static int g_running = 0;         /* re-entrancy guard for cb_run            */

/* live run currently on screen (owned by these globals once a run ends)    */
static double *g_live_t = NULL;
static double *g_live_y = NULL;
static int g_live_count = 0;
static int g_live_p = 0;

/* held (overlaid) runs; the list owns its arrays                            */
typedef struct {
    double *t, *y;
    int count, p;
    double t_end;
} HeldRun;
static HeldRun g_held[MAX_HELD_RUNS];
static int g_held_count = 0;

static double g_axis_t_end = 1.0; /* shared x-axis range [0, g_axis_t_end]   */

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150), RGB(0, 150, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

/* =============================================================================
 * 2. LINEAR ALGEBRA - Gaussian elimination with partial pivoting.
 * Solves M*dx = rhs (dim x dim, row-major); used only by Newton-Raphson.
 * ===========================================================================*/
static int solve_linear_system(const double *M, const double *rhs, int dim,
                                double *dx) {
    double a[MAX_NEWTON_DIM][MAX_NEWTON_DIM + 1];

    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) a[i][j] = M[i * dim + j];
        a[i][dim] = rhs[i];
    }
    for (int k = 0; k < dim; k++) {
        int piv = k;
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < dim; i++)
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        if (best < 1e-14) return -1;
        if (piv != k)
            for (int j = 0; j <= dim; j++) {
                double tmp = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = tmp;
            }
        for (int i = k + 1; i < dim; i++) {
            double f = a[i][k] / a[k][k];
            for (int j = k; j <= dim; j++) a[i][j] -= f * a[k][j];
        }
    }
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

/* u(t): hold outside the table, linear interpolation inside.                */
static void signal_eval(const Signal *sig, double t, double *u) {
    int last = sig->rows - 1;
    if (t <= sig->t[0]) {
        for (int j = 0; j < sig->m; j++) u[j] = sig->v[0][j];
        return;
    }
    if (t >= sig->t[last]) {
        for (int j = 0; j < sig->m; j++) u[j] = sig->v[last][j];
        return;
    }
    for (int k = 0; k < last; k++)
        if (t >= sig->t[k] && t < sig->t[k + 1]) {
            double span = sig->t[k + 1] - sig->t[k];
            double frac = (span > 1e-300) ? (t - sig->t[k]) / span : 1.0;
            for (int j = 0; j < sig->m; j++)
                u[j] = sig->v[k][j] + frac * (sig->v[k + 1][j] - sig->v[k][j]);
            return;
        }
}

/* f(t, x) = A*x + B*u(t)                                                    */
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

/* y = C*x + D*u(t)                                                          */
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
 * 4. NEWTON-RAPHSON (one generic routine) + IMPLICIT STAGE HELPERS
 *
 * newton_raphson solves R(z)=0 for any residual callback with a numerical
 * Jacobian; every implicit formula below funnels through it.
 * ===========================================================================*/
static int newton_raphson(residual_func_t residual, void *ctx, int dim,
                           double *z, double tol, int max_iter) {
    double r0[MAX_NEWTON_DIM], rp[MAX_NEWTON_DIM];
    double J[MAX_NEWTON_DIM * MAX_NEWTON_DIM];
    double neg_r[MAX_NEWTON_DIM], dz[MAX_NEWTON_DIM];
    double h = 1e-7;

    for (int iter = 0; iter < max_iter; iter++) {
        residual(z, r0, dim, ctx);

        for (int k = 0; k < dim; k++) {          /* finite-difference Jacobian */
            double saved = z[k];
            z[k] = saved + h;
            residual(z, rp, dim, ctx);
            z[k] = saved;
            for (int i = 0; i < dim; i++)
                J[i * dim + k] = (rp[i] - r0[i]) / h;
        }

        for (int i = 0; i < dim; i++) neg_r[i] = -r0[i];
        if (solve_linear_system(J, neg_r, dim, dz) != 0) return 1;

        double step_norm = 0.0;
        for (int i = 0; i < dim; i++) {
            z[i] += dz[i];
            step_norm += dz[i] * dz[i];
        }
        if (sqrt(step_norm) < tol) return 0;
    }
    return 1;
}

/* Single-stage implicit equation  z = base + coef*f(t_eval, z):
 * covers backward Euler, trapezoidal, both TR-BDF2 stages, BDF2 and the
 * Adams-Moulton corrector. Radau IIA (coupled stages) has its own residual. */
typedef struct {
    SolverState *st;
    double t_eval, coef;
    double base[MAX_N];
} ImplicitStageCtx;

static void implicit_stage_residual(const double *z, double *r, int dim,
                                     void *vctx) {
    ImplicitStageCtx *c = (ImplicitStageCtx *)vctx;
    double f[MAX_N];
    ode_rhs(c->st->sys, c->st->usig, c->t_eval, z, f);
    for (int i = 0; i < dim; i++)
        r[i] = z[i] - c->base[i] - c->coef * f[i];
}

static void solve_implicit_stage(SolverState *st, double t_eval, double coef,
                                  const double *base, double *z) {
    ImplicitStageCtx ctx;
    ctx.st = st;
    ctx.t_eval = t_eval;
    ctx.coef = coef;
    memcpy(ctx.base, base, (size_t)st->sys->n * sizeof(double));
    newton_raphson(implicit_stage_residual, &ctx, st->sys->n, z,
                    st->newton_tol, st->newton_max_iter);
}

/* Backward-Euler step of EXPLICIT size h (shared by the fixed BE solver,
 * Gear startup, implicit extrapolation and the ode23t error estimate).     */
static void be_step_h(SolverState *st, double t, const double *x, double h,
                       double *x_next) {
    memcpy(x_next, x, (size_t)st->sys->n * sizeof(double));
    solve_implicit_stage(st, t + h, h, x, x_next);
}

/* Trapezoidal step of explicit size h (fixed trapezoid solver and ode23t). */
static void tr_step_h(SolverState *st, double t, const double *x, double h,
                       double *x_next) {
    int n = st->sys->n;
    double f_n[MAX_N], base[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f_n);
    for (int i = 0; i < n; i++) base[i] = x[i] + 0.5 * h * f_n[i];
    memcpy(x_next, x, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + h, 0.5 * h, base, x_next);
}

/* =============================================================================
 * 5. FIXED-STEP SOLVERS - one function per method (step_func_t).
 * Math of each method is documented at the function head.
 * ===========================================================================*/

/* Forward Euler, order 1: x+ = x + h*f(t,x)                                 */
static void step_forward_euler(SolverState *st, double t, const double *x,
                                double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f);
    for (int i = 0; i < n; i++) x_next[i] = x[i] + h * f[i];
}

/* RK2 / Heun, order 2: average of slopes at both ends of the step.          */
static void step_rk2(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, k1[MAX_N], k2[MAX_N], xt[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * k1[i];
    ode_rhs(st->sys, st->usig, t + h, xt, k2);
    for (int i = 0; i < n; i++) x_next[i] = x[i] + 0.5 * h * (k1[i] + k2[i]);
}

/* RK3 / Kutta, order 3: x+ = x + h/6*(k1 + 4k2 + k3).                       */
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

/* RK4 classic, order 4.                                                     */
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
        x_next[i] = x[i] + h / 6.0 * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
}

/* RK5 (Butcher's 6-stage fifth-order method).                               */
static void step_rk5(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt;
    double k1[MAX_N], k2[MAX_N], k3[MAX_N], k4[MAX_N], k5[MAX_N], k6[MAX_N];
    double xt[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, k1);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * 0.25 * k1[i];
    ode_rhs(st->sys, st->usig, t + 0.25 * h, xt, k2);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * 0.125 * (k1[i] + k2[i]);
    ode_rhs(st->sys, st->usig, t + 0.25 * h, xt, k3);
    for (int i = 0; i < n; i++) xt[i] = x[i] + h * (-0.5 * k2[i] + k3[i]);
    ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k4);
    for (int i = 0; i < n; i++)
        xt[i] = x[i] + h * (3.0/16.0 * k1[i] + 9.0/16.0 * k4[i]);
    ode_rhs(st->sys, st->usig, t + 0.75 * h, xt, k5);
    for (int i = 0; i < n; i++)
        xt[i] = x[i] + h / 7.0 * (-3.0*k1[i] + 2.0*k2[i] + 12.0*k3[i]
                                   - 12.0*k4[i] + 8.0*k5[i]);
    ode_rhs(st->sys, st->usig, t + h, xt, k6);

    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + h / 90.0 * (7.0*k1[i] + 32.0*k3[i] + 12.0*k4[i]
                                        + 32.0*k5[i] + 7.0*k6[i]);
}

/* newest-first f history for the multistep methods                          */
static void push_f_history(SolverState *st, const double *f_n) {
    int n = st->sys->n;
    for (int k = MAX_FHIST - 1; k > 0; k--)
        memcpy(st->fhist[k], st->fhist[k - 1], (size_t)n * sizeof(double));
    memcpy(st->fhist[0], f_n, (size_t)n * sizeof(double));
    if (st->hist_count < MAX_FHIST) st->hist_count++;
}

/* Adams-Bashforth 4 (explicit multistep, order 4). RK4 self-start.
 *   x+ = x + h/24*(55 f_n - 59 f_{n-1} + 37 f_{n-2} - 9 f_{n-3})            */
static void step_ab4(SolverState *st, double t, const double *x,
                      double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f_n);
    if (st->hist_count < MAX_FHIST) {
        step_rk4(st, t, x, x_next);
    } else {
        for (int i = 0; i < n; i++)
            x_next[i] = x[i] + h / 24.0 *
                (55.0*f_n[i] - 59.0*st->fhist[0][i]
                 + 37.0*st->fhist[1][i] - 9.0*st->fhist[2][i]);
    }
    push_f_history(st, f_n);
}

/* Backward Euler (implicit, order 1, L-stable).                             */
static void step_backward_euler(SolverState *st, double t, const double *x,
                                 double *x_next) {
    be_step_h(st, t, x, st->dt, x_next);
}

/* Trapezoidal / Crank-Nicolson (implicit, order 2, A-stable).               */
static void step_trapezoidal(SolverState *st, double t, const double *x,
                              double *x_next) {
    tr_step_h(st, t, x, st->dt, x_next);
}

/* TR-BDF2 (implicit composite, order 2, L-stable), gamma = 2 - sqrt(2):
 *   stage 1: trapezoid to t+g*h;  stage 2: BDF2 over [t, t+h].              */
static void step_trbdf2(SolverState *st, double t, const double *x,
                         double *x_next) {
    int n = st->sys->n;
    double h = st->dt, g = 2.0 - sqrt(2.0);
    double f_n[MAX_N], base[MAX_N], xg[MAX_N];

    ode_rhs(st->sys, st->usig, t, x, f_n);
    for (int i = 0; i < n; i++) base[i] = x[i] + 0.5 * g * h * f_n[i];
    memcpy(xg, x, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + g * h, 0.5 * g * h, base, xg);

    double c_g = 1.0 / (g * (2.0 - g));
    double c_n = (1.0 - g) * (1.0 - g) / (g * (2.0 - g));
    double coef = (1.0 - g) / (2.0 - g) * h;
    for (int i = 0; i < n; i++) base[i] = c_g * xg[i] - c_n * x[i];
    memcpy(x_next, xg, (size_t)n * sizeof(double));
    solve_implicit_stage(st, t + h, coef, base, x_next);
}

/* Radau IIA 2-stage (fully implicit RK, order 3, L-stable, stiffly
 * accurate: x+ = X2). Both stage states solved simultaneously (2n Newton). */
static const double RADAU_A[2][2] = {
    { 5.0/12.0, -1.0/12.0 },
    { 3.0/4.0,   1.0/4.0  }
};
static const double RADAU_C[2] = { 1.0/3.0, 1.0 };

typedef struct {
    SolverState *st;
    double t_n;
    double x_n[MAX_N];
} RadauCtx;

static void radau_residual(const double *z, double *r, int dim, void *vctx) {
    RadauCtx *c = (RadauCtx *)vctx;
    int n = c->st->sys->n;
    double h = c->st->dt, f[2][MAX_N];
    (void)dim;
    for (int s = 0; s < 2; s++)
        ode_rhs(c->st->sys, c->st->usig, c->t_n + RADAU_C[s]*h, &z[s*n], f[s]);
    for (int s = 0; s < 2; s++)
        for (int k = 0; k < n; k++)
            r[s*n + k] = z[s*n + k] - c->x_n[k]
                         - h * (RADAU_A[s][0]*f[0][k] + RADAU_A[s][1]*f[1][k]);
}

static void step_radau2a(SolverState *st, double t, const double *x,
                          double *x_next) {
    int n = st->sys->n;
    double z[2 * MAX_N];
    RadauCtx ctx;
    ctx.st = st;
    ctx.t_n = t;
    memcpy(ctx.x_n, x, (size_t)n * sizeof(double));
    memcpy(&z[0], x, (size_t)n * sizeof(double));
    memcpy(&z[n], x, (size_t)n * sizeof(double));
    newton_raphson(radau_residual, &ctx, 2 * n, z,
                    st->newton_tol, st->newton_max_iter);
    memcpy(x_next, &z[n], (size_t)n * sizeof(double));
}

/* Gear / BDF2 (implicit multistep, order 2). Backward-Euler startup.
 *   x+ = (4 x_n - x_{n-1})/3 + (2h/3) f(t+h, x+)                            */
static void step_gear_bdf2(SolverState *st, double t, const double *x,
                            double *x_next) {
    int n = st->sys->n;
    double h = st->dt, base[MAX_N];
    if (st->step_index == 0) {
        be_step_h(st, t, x, h, x_next);
    } else {
        for (int i = 0; i < n; i++)
            base[i] = (4.0 * x[i] - st->xprev[i]) / 3.0;
        memcpy(x_next, x, (size_t)n * sizeof(double));
        solve_implicit_stage(st, t + h, 2.0 * h / 3.0, base, x_next);
    }
    memcpy(st->xprev, x, (size_t)n * sizeof(double));
}

/* Adams-Bashforth-Moulton 4 (predictor-corrector). AB4 predicts, the AM4
 * corrector is solved implicitly with Newton (predictor = initial guess).  */
static void step_abm4(SolverState *st, double t, const double *x,
                       double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N], base[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f_n);
    if (st->hist_count < MAX_FHIST) {
        step_rk4(st, t, x, x_next);
    } else {
        for (int i = 0; i < n; i++)                      /* AB4 predictor */
            x_next[i] = x[i] + h / 24.0 *
                (55.0*f_n[i] - 59.0*st->fhist[0][i]
                 + 37.0*st->fhist[1][i] - 9.0*st->fhist[2][i]);
        for (int i = 0; i < n; i++)                      /* AM4 corrector */
            base[i] = x[i] + h / 24.0 *
                (19.0*f_n[i] - 5.0*st->fhist[0][i] + st->fhist[1][i]);
        solve_implicit_stage(st, t + h, 9.0 * h / 24.0, base, x_next);
    }
    push_f_history(st, f_n);
}

/* newest-first x history (only Milne-Simpson uses it)                       */
static void push_x_history(SolverState *st, const double *x_n) {
    int n = st->sys->n;
    for (int k = MAX_FHIST - 1; k > 0; k--)
        memcpy(st->xhist[k], st->xhist[k - 1], (size_t)n * sizeof(double));
    memcpy(st->xhist[0], x_n, (size_t)n * sizeof(double));
    if (st->xhist_count < MAX_FHIST) st->xhist_count++;
}

/* Milne-Simpson predictor-corrector (implicit multistep, order 4).
 *
 * METHODOLOGY
 *   Both formulas come from integrating the ODE  x' = f(t,x)  over several
 *   steps and replacing f by an interpolating polynomial through known
 *   samples (the classic "method of undetermined coefficients" applied to
 *   open/closed Newton-Cotes rules):
 *
 *   PREDICTOR - Milne's formula (open rule over 4 back-steps):
 *       x_{n+1}^P = x_{n-3} + (4h/3) * (2 f_n - f_{n-1} + 2 f_{n-2})
 *   It is explicit: it extrapolates using already-known derivative values.
 *
 *   CORRECTOR - Simpson's rule over [t_{n-1}, t_{n+1}]:
 *       x_{n+1}   = x_{n-1} + (h/3) * (f_{n+1} + 4 f_n + f_{n-1})
 *   It is implicit through f_{n+1} = f(t_{n+1}, x_{n+1}); we solve it with
 *   the shared Newton-Raphson (base = x_{n-1} + h/3*(4 f_n + f_{n-1}),
 *   coefficient of f_{n+1} = h/3), using the Milne prediction as the
 *   initial guess, so Newton usually converges in 1-2 iterations.
 *
 *   STARTUP: the formulas need x_{n-1}, x_{n-3} and f_{n-1}, f_{n-2}; the
 *   first 3 steps are therefore taken with single-step RK4 (same order 4,
 *   so the overall accuracy is preserved) while the history fills up.       */
static void step_milne_simpson(SolverState *st, double t, const double *x,
                                double *x_next) {
    int n = st->sys->n;
    double h = st->dt, f_n[MAX_N], base[MAX_N];
    ode_rhs(st->sys, st->usig, t, x, f_n);

    if (st->hist_count < MAX_FHIST || st->xhist_count < MAX_FHIST) {
        step_rk4(st, t, x, x_next);           /* RK4 self-start (order 4)  */
    } else {
        /* Milne predictor: x+ = x_{n-3} + 4h/3 (2f_n - f_{n-1} + 2f_{n-2}) */
        for (int i = 0; i < n; i++)
            x_next[i] = st->xhist[2][i] + 4.0 * h / 3.0 *
                (2.0 * f_n[i] - st->fhist[0][i] + 2.0 * st->fhist[1][i]);

        /* Simpson corrector: x+ = x_{n-1} + h/3 (f(t+h,x+) + 4f_n + f_{n-1})
         * solved implicitly; the predictor above is Newton's first guess.  */
        for (int i = 0; i < n; i++)
            base[i] = st->xhist[0][i]
                      + h / 3.0 * (4.0 * f_n[i] + st->fhist[0][i]);
        solve_implicit_stage(st, t + h, h / 3.0, base, x_next);
    }
    push_f_history(st, f_n);                  /* f_n becomes f_{n-1}        */
    push_x_history(st, x);                    /* x_n becomes x_{n-1}        */
}

/* Implicit extrapolation: Richardson-extrapolated backward Euler, order 2.
 *   x+ = 2*(two BE half-steps) - (one BE full step)                         */
static void step_impl_extrapolation(SolverState *st, double t, const double *x,
                                     double *x_next) {
    int n = st->sys->n;
    double h = st->dt, xa[MAX_N], xm[MAX_N], xb[MAX_N];
    be_step_h(st, t, x, h, xa);
    be_step_h(st, t, x, 0.5 * h, xm);
    be_step_h(st, t + 0.5 * h, xm, 0.5 * h, xb);
    for (int i = 0; i < n; i++) x_next[i] = 2.0 * xb[i] - xa[i];
}

/* =============================================================================
 * 6. ADAPTIVE SOLVERS WITH ERROR CONTROL
 *
 * Embedded pairs: each attempted step yields a high- and a low-order
 * result; their difference estimates the local error. The weighted RMS
 * norm below compares it against  atol + rtol*|x| ; err_norm <= 1 accepts
 * the step. Step-size update: h_new = h * 0.9 * err_norm^(-1/(order+1)),
 * clamped to [0.2, 5]x and to [h_min, h_max].
 * ===========================================================================*/

/* weighted RMS norm of the error estimate                                   */
static double error_norm(const double *e, const double *x_old,
                          const double *x_new, int n,
                          double rtol, double atol) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double sc = atol + rtol * fmax(fabs(x_old[i]), fabs(x_new[i]));
        double q = e[i] / sc;
        sum += q * q;
    }
    return sqrt(sum / n);
}

/* common step-size update factor, clamped                                   */
static double step_factor(double en, double inv_order) {
    double fac = (en > 1e-14) ? 0.9 * pow(en, -inv_order) : 5.0;
    if (fac < 0.2) fac = 0.2;
    if (fac > 5.0) fac = 5.0;
    return fac;
}

/* ode45: Dormand-Prince 4(5) embedded pair, 7 stages, order 5 propagated.  */
static void adaptive_ode45(SolverState *st, double t, const double *x,
                            double h_try, double h_cap,
                            double *x_next, double *h_used, double *h_next) {
    int n = st->sys->n;
    double k[7][MAX_N], xt[MAX_N], x5[MAX_N], x4[MAX_N], e[MAX_N];
    double h = fmin(h_try, h_cap);
    if (h < st->h_min) h = fmin(st->h_min, h_cap);

    /* Dormand-Prince tableau */
    static const double c[7] = { 0, 1.0/5, 3.0/10, 4.0/5, 8.0/9, 1.0, 1.0 };
    static const double a[7][6] = {
        {0},
        {1.0/5},
        {3.0/40, 9.0/40},
        {44.0/45, -56.0/15, 32.0/9},
        {19372.0/6561, -25360.0/2187, 64448.0/6561, -212.0/729},
        {9017.0/3168, -355.0/33, 46732.0/5247, 49.0/176, -5103.0/18656},
        {35.0/384, 0, 500.0/1113, 125.0/192, -2187.0/6784, 11.0/84}
    };
    static const double b5[7] = { 35.0/384, 0, 500.0/1113, 125.0/192,
                                  -2187.0/6784, 11.0/84, 0 };
    static const double b4[7] = { 5179.0/57600, 0, 7571.0/16695, 393.0/640,
                                  -92097.0/339200, 187.0/2100, 1.0/40 };

    for (int attempt = 0; attempt < 30; attempt++) {
        for (int s = 0; s < 7; s++) {
            for (int i = 0; i < n; i++) {
                double acc = 0.0;
                for (int j = 0; j < s; j++) acc += a[s][j] * k[j][i];
                xt[i] = x[i] + h * acc;
            }
            ode_rhs(st->sys, st->usig, t + c[s] * h, xt, k[s]);
        }
        for (int i = 0; i < n; i++) {
            double s5 = 0.0, s4 = 0.0;
            for (int s = 0; s < 7; s++) {
                s5 += b5[s] * k[s][i];
                s4 += b4[s] * k[s][i];
            }
            x5[i] = x[i] + h * s5;
            x4[i] = x[i] + h * s4;
            e[i] = x5[i] - x4[i];
        }
        double en = error_norm(e, x, x5, n, st->rtol, st->atol);
        if (en <= 1.0 || h <= st->h_min * 1.000001) {   /* accept */
            memcpy(x_next, x5, (size_t)n * sizeof(double));
            *h_used = h;
            *h_next = fmin(fmax(h * step_factor(en, 1.0/5.0), st->h_min),
                           st->h_max);
            return;
        }
        h *= fmax(0.1, 0.9 * pow(en, -1.0/5.0));        /* reject, shrink */
        if (h < st->h_min) h = st->h_min;
    }
    memcpy(x_next, x5, (size_t)n * sizeof(double));     /* give up gracefully */
    *h_used = h;
    *h_next = h;
}

/* ode23: Bogacki-Shampine 3(2) embedded pair, order 3 propagated.           */
static void adaptive_ode23(SolverState *st, double t, const double *x,
                            double h_try, double h_cap,
                            double *x_next, double *h_used, double *h_next) {
    int n = st->sys->n;
    double k1[MAX_N], k2[MAX_N], k3[MAX_N], k4[MAX_N];
    double xt[MAX_N], x3[MAX_N], x2[MAX_N], e[MAX_N];
    double h = fmin(h_try, h_cap);
    if (h < st->h_min) h = fmin(st->h_min, h_cap);

    for (int attempt = 0; attempt < 30; attempt++) {
        ode_rhs(st->sys, st->usig, t, x, k1);
        for (int i = 0; i < n; i++) xt[i] = x[i] + 0.5 * h * k1[i];
        ode_rhs(st->sys, st->usig, t + 0.5 * h, xt, k2);
        for (int i = 0; i < n; i++) xt[i] = x[i] + 0.75 * h * k2[i];
        ode_rhs(st->sys, st->usig, t + 0.75 * h, xt, k3);

        for (int i = 0; i < n; i++)                     /* 3rd-order result */
            x3[i] = x[i] + h * (2.0/9.0*k1[i] + 1.0/3.0*k2[i] + 4.0/9.0*k3[i]);
        ode_rhs(st->sys, st->usig, t + h, x3, k4);

        for (int i = 0; i < n; i++) {                   /* embedded 2nd order */
            x2[i] = x[i] + h * (7.0/24.0*k1[i] + 1.0/4.0*k2[i]
                                 + 1.0/3.0*k3[i] + 1.0/8.0*k4[i]);
            e[i] = x3[i] - x2[i];
        }
        double en = error_norm(e, x, x3, n, st->rtol, st->atol);
        if (en <= 1.0 || h <= st->h_min * 1.000001) {
            memcpy(x_next, x3, (size_t)n * sizeof(double));
            *h_used = h;
            *h_next = fmin(fmax(h * step_factor(en, 1.0/3.0), st->h_min),
                           st->h_max);
            return;
        }
        h *= fmax(0.1, 0.9 * pow(en, -1.0/3.0));
        if (h < st->h_min) h = st->h_min;
    }
    memcpy(x_next, x3, (size_t)n * sizeof(double));
    *h_used = h;
    *h_next = h;
}

/* ode23t-style: adaptive TRAPEZOIDAL rule (A-stable, good for mildly stiff
 * problems). Error estimate = difference between the trapezoidal result
 * (order 2) and a backward-Euler result (order 1) over the same step; the
 * step-size exponent 1/2 matches the order-1 estimate. Both sub-solves
 * reuse the shared Newton-Raphson.                                          */
static void adaptive_ode23t(SolverState *st, double t, const double *x,
                             double h_try, double h_cap,
                             double *x_next, double *h_used, double *h_next) {
    int n = st->sys->n;
    double x_tr[MAX_N], x_be[MAX_N], e[MAX_N];
    double h = fmin(h_try, h_cap);
    if (h < st->h_min) h = fmin(st->h_min, h_cap);

    for (int attempt = 0; attempt < 30; attempt++) {
        tr_step_h(st, t, x, h, x_tr);                   /* order 2 */
        be_step_h(st, t, x, h, x_be);                   /* order 1 */
        for (int i = 0; i < n; i++) e[i] = x_tr[i] - x_be[i];

        double en = error_norm(e, x, x_tr, n, st->rtol, st->atol);
        if (en <= 1.0 || h <= st->h_min * 1.000001) {
            memcpy(x_next, x_tr, (size_t)n * sizeof(double));
            *h_used = h;
            *h_next = fmin(fmax(h * step_factor(en, 1.0/2.0), st->h_min),
                           st->h_max);
            return;
        }
        h *= fmax(0.1, 0.9 * pow(en, -1.0/2.0));
        if (h < st->h_min) h = st->h_min;
    }
    memcpy(x_next, x_tr, (size_t)n * sizeof(double));
    *h_used = h;
    *h_next = h;
}

/* =============================================================================
 * 7. SOLVER REGISTRY - the drop-down and the drivers are generated from
 * this table; each entry carries its function POINTER (fixed or adaptive).
 * ===========================================================================*/
typedef struct {
    const char *name;             /* drop-down text                          */
    int adaptive;                 /* 0 = fixed step, 1 = error-controlled    */
    int implicit;                 /* 1 -> Newton settings are used           */
    step_func_t fixed_fn;         /* valid when adaptive == 0                */
    adaptive_step_t adaptive_fn;  /* valid when adaptive == 1                */
} SolverEntry;

static const SolverEntry SOLVER_TABLE[] = {
    { "Fixed | Forward Euler (expl, o1)",        0, 0, step_forward_euler,      NULL },
    { "Fixed | RK2 Heun (expl, o2)",             0, 0, step_rk2,                NULL },
    { "Fixed | RK3 Kutta (expl, o3)",            0, 0, step_rk3,                NULL },
    { "Fixed | RK4 classic (expl, o4)",          0, 0, step_rk4,                NULL },
    { "Fixed | RK5 Butcher (expl, o5)",          0, 0, step_rk5,                NULL },
    { "Fixed | Adams-Bashforth 4 (expl, o4)",    0, 0, step_ab4,                NULL },
    { "Fixed | Backward Euler (impl, o1)",       0, 1, step_backward_euler,     NULL },
    { "Fixed | Trapezoidal (impl, o2)",          0, 1, step_trapezoidal,        NULL },
    { "Fixed | TR-BDF2 (impl, o2)",              0, 1, step_trbdf2,             NULL },
    { "Fixed | Radau IIA (impl, o3)",            0, 1, step_radau2a,            NULL },
    { "Fixed | Gear BDF2 (impl, o2)",            0, 1, step_gear_bdf2,          NULL },
    { "Fixed | ABM4 pred-corr (impl, o4)",       0, 1, step_abm4,               NULL },
    { "Fixed | Milne-Simpson pred-corr (impl, o4)", 0, 1, step_milne_simpson,   NULL },
    { "Fixed | Impl. extrapolation (impl, o2)",  0, 1, step_impl_extrapolation, NULL },
    { "Adaptive | ode45 Dormand-Prince 4(5)",    1, 0, NULL, adaptive_ode45  },
    { "Adaptive | ode23 Bogacki-Shampine 2(3)",  1, 0, NULL, adaptive_ode23  },
    { "Adaptive | ode23t adaptive trapezoid",    1, 1, NULL, adaptive_ode23t },
};
#define NUM_SOLVERS ((int)(sizeof(SOLVER_TABLE) / sizeof(SOLVER_TABLE[0])))

/* =============================================================================
 * 8. RUN LOGGING - growable arrays of (t, y) samples. Adaptive solvers do
 * not know their sample count in advance, so the log grows on demand.
 * ===========================================================================*/
typedef struct {
    double *t;                    /* sample times                            */
    double *y;                    /* outputs, row-major [count][p]           */
    int count, cap, p;
} RunLog;

static int runlog_push(RunLog *log, double t, const double *y) {
    if (log->count >= MAX_SAMPLES) return -1;
    if (log->count == log->cap) {
        int new_cap = (log->cap == 0) ? 4096 : log->cap * 2;
        double *nt = realloc(log->t, (size_t)new_cap * sizeof(double));
        if (!nt) return -1;
        log->t = nt;
        double *ny = realloc(log->y, (size_t)new_cap * log->p * sizeof(double));
        if (!ny) return -1;
        log->y = ny;
        log->cap = new_cap;
    }
    log->t[log->count] = t;
    memcpy(&log->y[log->count * log->p], y, (size_t)log->p * sizeof(double));
    log->count++;
    return 0;
}

/* =============================================================================
 * 9. PLOT STATE & GUI REDRAW PLUMBING
 * ===========================================================================*/

/* pointers to the run currently being drawn live (into a RunLog's buffers) */
static const double *g_draw_t = NULL;
static const double *g_draw_y = NULL;
static int g_draw_count = 0;
static int g_draw_p = 0;

/* keep the window responsive while the solver loop runs on the GUI thread  */
static void pump_messages_nonblocking(void) {
    MSG msg;
    while (PeekMessage(&msg, NULL, 0, 0, PM_REMOVE)) {
        if (msg.message == WM_QUIT) {
            g_window_closed = 1;
            PostQuitMessage(0);   /* re-post so the main loop terminates too */
            return;
        }
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }
}

static void redraw_plot_now(const double *t, const double *y, int count, int p) {
    if (g_window_closed) return;
    g_draw_t = t;
    g_draw_y = y;
    g_draw_count = count;
    g_draw_p = p;
    InvalidateRect(g_hwnd, NULL, FALSE);
    UpdateWindow(g_hwnd);
    pump_messages_nonblocking();
}

/* move the live run onto the held list (called when HOLD is checked)       */
static void hold_live_run(void) {
    if (!g_live_t || g_live_count < 2) return;
    if (g_held_count == MAX_HELD_RUNS) {                /* drop the oldest */
        free(g_held[0].t);
        free(g_held[0].y);
        memmove(&g_held[0], &g_held[1],
                (size_t)(MAX_HELD_RUNS - 1) * sizeof(HeldRun));
        g_held_count--;
    }
    g_held[g_held_count].t = g_live_t;
    g_held[g_held_count].y = g_live_y;
    g_held[g_held_count].count = g_live_count;
    g_held[g_held_count].p = g_live_p;
    g_held[g_held_count].t_end = g_live_t[g_live_count - 1];
    g_held_count++;
    g_live_t = NULL;              /* ownership transferred */
    g_live_y = NULL;
    g_live_count = 0;
}

static void free_live_run(void) {
    free(g_live_t);
    free(g_live_y);
    g_live_t = NULL;
    g_live_y = NULL;
    g_live_count = 0;
}

static void clear_held_runs(void) {
    for (int r = 0; r < g_held_count; r++) {
        free(g_held[r].t);
        free(g_held[r].y);
    }
    g_held_count = 0;
}

/* shared x-axis: longest end time among held runs and the upcoming run     */
static double axis_time_end(double sim_time) {
    double t = sim_time;
    for (int r = 0; r < g_held_count; r++)
        if (g_held[r].t_end > t) t = g_held[r].t_end;
    return t;
}

/* =============================================================================
 * 10. SIMULATION DRIVERS - the loops shared by all solvers of a family.
 * Both log samples, keep the GUI responsive, honor STOP and redraw
 * periodically. They are the bridge between solver callbacks (function
 * pointers) and the output callbacks (plot + status).
 * ===========================================================================*/

/* fixed-step loop: N = sim_time/dt uniform steps                            */
static int drive_fixed(step_func_t step, SolverState *st, const double *x0,
                        double sim_time, double dt, RunLog *log) {
    int n = st->sys->n;
    double x[MAX_N], x_next[MAX_N], y[MAX_P];
    memcpy(x, x0, (size_t)n * sizeof(double));

    int steps = (int)(sim_time / dt);
    int redraw_every = steps / 100;
    if (redraw_every < 1) redraw_every = 1;

    for (int i = 0; i <= steps; i++) {
        double t = i * dt;
        compute_output(st->sys, st->usig, t, x, y);
        if (runlog_push(log, t, y) != 0) return 2;      /* out of memory/cap */

        pump_messages_nonblocking();
        if (g_stop_requested || g_window_closed) return 1;

        if (i % redraw_every == 0 || i == steps) {
            redraw_plot_now(log->t, log->y, log->count, log->p);
            Sleep(5);
        }
        if (i < steps) {
            step(st, t, x, x_next);
            memcpy(x, x_next, (size_t)n * sizeof(double));
            st->step_index++;
        }
    }
    return 0;
}

/* adaptive loop: the solver chooses each step size; time samples are
 * non-uniform. Redraw every few accepted steps.                             */
static int drive_adaptive(adaptive_step_t astep, SolverState *st,
                           const double *x0, double sim_time, double h_init,
                           RunLog *log) {
    int n = st->sys->n;
    double x[MAX_N], x_next[MAX_N], y[MAX_P];
    memcpy(x, x0, (size_t)n * sizeof(double));

    double t = 0.0, h = h_init;
    compute_output(st->sys, st->usig, 0.0, x, y);
    if (runlog_push(log, 0.0, y) != 0) return 2;

    int accepted = 0;
    while (t < sim_time * (1.0 - 1e-12)) {
        pump_messages_nonblocking();
        if (g_stop_requested || g_window_closed) return 1;

        double h_used, h_next;
        astep(st, t, x, h, sim_time - t, x_next, &h_used, &h_next);
        t += h_used;
        h = h_next;
        memcpy(x, x_next, (size_t)n * sizeof(double));
        st->step_index++;

        compute_output(st->sys, st->usig, t, x, y);
        if (runlog_push(log, t, y) != 0) return 2;

        if (++accepted % 10 == 0) {
            redraw_plot_now(log->t, log->y, log->count, log->p);
            Sleep(5);
        }
    }
    return 0;
}

/* =============================================================================
 * 11. OUTPUT CALLBACKS
 * ===========================================================================*/

/* status line callback: printf-style message into the panel                 */
static void cb_status(const char *fmt, ...) {
    char buf[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    SetWindowTextA(CTL(IDC_STATUS), buf);
}

/* draw the polylines + legend entries of one run                            */
static void draw_curves(HDC hdc, int ml, int mt, int pw, int ph,
                         int legend_x, double y_min, double y_max, double t1,
                         const double *t, const double *ylog, int ns, int p,
                         int color_base, int run_no, int *legend_row) {
    char buf[32];
    if (ns < 2 || t1 <= 0.0) return;

    for (int i = 0; i < p; i++) {
        COLORREF color = PLOT_PALETTE[(color_base + i) % PLOT_PALETTE_N];
        HPEN pen = CreatePen(PS_SOLID, 2, color);
        HPEN prev = (HPEN)SelectObject(hdc, pen);
        for (int s = 0; s < ns; s++) {
            int x_px = ml + (int)(t[s] / t1 * pw);
            int y_px = mt + (int)((y_max - ylog[s*p + i]) / (y_max - y_min) * ph);
            if (s == 0) MoveToEx(hdc, x_px, y_px, NULL);
            else LineTo(hdc, x_px, y_px);
        }
        SelectObject(hdc, prev);
        DeleteObject(pen);

        int ly = mt + (*legend_row) * 18;
        (*legend_row)++;
        HPEN lpen = CreatePen(PS_SOLID, 3, color);
        HPEN lprev = (HPEN)SelectObject(hdc, lpen);
        MoveToEx(hdc, legend_x, ly + 6, NULL);
        LineTo(hdc, legend_x + 20, ly + 6);
        SelectObject(hdc, lprev);
        DeleteObject(lpen);
        snprintf(buf, sizeof(buf), "r%d y%d", run_no, i + 1);
        TextOutA(hdc, legend_x + 24, ly, buf, (int)strlen(buf));
    }
}

/* paint callback: renders the whole plot panel (axes + held + live runs)   */
static void cb_paint(HDC hdc, int w, int h) {
    /* plot panel geometry: everything right of the control panel            */
    int px = PANEL_W + 10, py = 10;
    int panel_w = w - px - 10, panel_h = h - 20;
    if (panel_w < 120 || panel_h < 80) return;

    /* panel frame */
    HPEN frame = CreatePen(PS_SOLID, 1, RGB(160, 160, 160));
    HPEN oldp = (HPEN)SelectObject(hdc, frame);
    SelectObject(hdc, GetStockObject(NULL_BRUSH));
    Rectangle(hdc, px, py, px + panel_w, py + panel_h);
    SelectObject(hdc, oldp);
    DeleteObject(frame);

    int have_live = (g_draw_y != NULL && g_draw_count >= 2);
    if (!have_live && g_held_count == 0) return;

    int ml = px + 60;             /* leave room for y-axis labels            */
    int mt = py + 18;
    int legend_w = 80;
    int pw = panel_w - 60 - legend_w - 20;
    int ph = panel_h - 18 - 35;
    int legend_x = ml + pw + 12;
    if (pw < 40 || ph < 40) return;

    /* y auto-scale over all held runs plus the live run                     */
    double y_min = 0.0, y_max = 0.0;
    int first = 1;
    for (int r = 0; r < g_held_count; r++)
        for (int s = 0; s < g_held[r].count; s++)
            for (int i = 0; i < g_held[r].p; i++) {
                double v = g_held[r].y[s * g_held[r].p + i];
                if (first) { y_min = y_max = v; first = 0; }
                if (v < y_min) y_min = v;
                if (v > y_max) y_max = v;
            }
    if (have_live)
        for (int s = 0; s < g_draw_count; s++)
            for (int i = 0; i < g_draw_p; i++) {
                double v = g_draw_y[s * g_draw_p + i];
                if (first) { y_min = y_max = v; first = 0; }
                if (v < y_min) y_min = v;
                if (v > y_max) y_max = v;
            }
    if (first) return;
    if (fabs(y_max - y_min) < 1e-12) { y_max += 1.0; y_min -= 1.0; }

    double t1 = (g_axis_t_end > 0.0) ? g_axis_t_end : 1.0;

    /* axes + labels */
    HPEN axis = CreatePen(PS_SOLID, 1, RGB(0, 0, 0));
    HPEN olda = (HPEN)SelectObject(hdc, axis);
    MoveToEx(hdc, ml, mt, NULL);
    LineTo(hdc, ml, mt + ph);
    LineTo(hdc, ml + pw, mt + ph);
    SelectObject(hdc, olda);
    DeleteObject(axis);

    char buf[64];
    SetBkMode(hdc, TRANSPARENT);
    snprintf(buf, sizeof(buf), "%.4g", y_max);
    TextOutA(hdc, px + 4, mt - 7, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", y_min);
    TextOutA(hdc, px + 4, mt + ph - 8, buf, (int)strlen(buf));
    TextOutA(hdc, ml - 4, mt + ph + 8, "0", 1);
    snprintf(buf, sizeof(buf), "%.4g s", t1);
    TextOutA(hdc, ml + pw - 45, mt + ph + 8, buf, (int)strlen(buf));

    /* held runs first, live run on top                                      */
    int legend_row = 0;
    for (int r = 0; r < g_held_count; r++)
        draw_curves(hdc, ml, mt, pw, ph, legend_x, y_min, y_max, t1,
                    g_held[r].t, g_held[r].y, g_held[r].count, g_held[r].p,
                    r, r + 1, &legend_row);
    if (have_live)
        draw_curves(hdc, ml, mt, pw, ph, legend_x, y_min, y_max, t1,
                    g_draw_t, g_draw_y, g_draw_count, g_draw_p,
                    g_held_count, g_held_count + 1, &legend_row);
}

/* =============================================================================
 * 12. INPUT CALLBACKS - text-box parsing into system + solver settings
 * ===========================================================================*/

/* Parse "[a,b;c,d]" (',' or spaces between columns, ';' between rows) into
 * a row-major array. Returns 0 and the dimensions on success, -1 on error. */
static int parse_bracket_matrix(const char *line, double *out, int max_elems,
                                 int *rows_out, int *cols_out) {
    const char *open = strchr(line, '[');
    const char *close = strrchr(line, ']');
    if (!open || !close || close <= open) return -1;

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

        int c = 0;
        char *ptr = row_str;
        for (;;) {
            while (*ptr == ' ' || *ptr == '\t' || *ptr == ',') ptr++;
            if (*ptr == '\0') break;
            char *end;
            double v = strtod(ptr, &end);
            if (end == ptr) return -1;
            if (total >= max_elems) return -1;
            out[total++] = v;
            c++;
            ptr = end;
        }
        if (c > 0) {
            if (cols < 0) cols = c;
            else if (c != cols) return -1;
            rows++;
        }
        row_str = semi ? semi + 1 : NULL;
    }
    if (rows == 0 || cols <= 0) return -1;
    *rows_out = rows;
    *cols_out = cols;
    return 0;
}

/* read one edit box into buf; returns buf for convenience                   */
static const char *get_edit(int id, char *buf, int size) {
    GetWindowTextA(CTL(id), buf, size);
    return buf;
}

/* parse a single double out of an edit box; 0 = ok                          */
static int get_edit_double(int id, double *val) {
    char buf[64];
    get_edit(id, buf, sizeof(buf));
    return (sscanf(buf, "%lf", val) == 1) ? 0 : -1;
}

static int get_edit_int(int id, int *val) {
    char buf[64];
    get_edit(id, buf, sizeof(buf));
    return (sscanf(buf, "%d", val) == 1) ? 0 : -1;
}

/* Collected + validated user input for one run                              */
typedef struct {
    StateSpaceSystem sys;
    Signal usig;
    double x0[MAX_N];
    int solver_idx;
    double sim_time, dt;
    double newton_tol;
    int newton_iter;
    double rtol, atol;
    int hold;
} RunConfig;

/* THE input callback: reads every control, infers n/m/p from the matrix
 * shapes, cross-checks consistency and fills RunConfig.
 * Returns 0 on success; on failure a status message says what is wrong.    */
static int cb_collect_inputs(RunConfig *cfg) {
    char text[MAX_LINE];
    double tmp[MAX_SIG_ROWS * (MAX_M + 1)];
    int rows, cols;

    /* --- A: must be square, defines n --- */
    get_edit(IDC_EDIT_A, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_N * MAX_N, &rows, &cols) != 0
        || rows != cols || rows > MAX_N) {
        cb_status("error: A must be a square matrix up to %dx%d, e.g. [0,1;-2,-3]",
                  MAX_N, MAX_N);
        return -1;
    }
    cfg->sys.n = rows;
    memcpy(cfg->sys.A, tmp, (size_t)(rows * cols) * sizeof(double));

    /* --- B: n rows, defines m --- */
    get_edit(IDC_EDIT_B, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_N * MAX_M, &rows, &cols) != 0
        || rows != cfg->sys.n || cols > MAX_M) {
        cb_status("error: B must have %d row(s) (same as A) and up to %d columns",
                  cfg->sys.n, MAX_M);
        return -1;
    }
    cfg->sys.m = cols;
    memcpy(cfg->sys.B, tmp, (size_t)(rows * cols) * sizeof(double));

    /* --- C: n columns, defines p --- */
    get_edit(IDC_EDIT_C, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_P * MAX_N, &rows, &cols) != 0
        || cols != cfg->sys.n || rows > MAX_P) {
        cb_status("error: C must have %d column(s) (same as A) and up to %d rows",
                  cfg->sys.n, MAX_P);
        return -1;
    }
    cfg->sys.p = rows;
    memcpy(cfg->sys.C, tmp, (size_t)(rows * cols) * sizeof(double));

    /* --- D: p x m --- */
    get_edit(IDC_EDIT_D, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_P * MAX_M, &rows, &cols) != 0
        || rows != cfg->sys.p || cols != cfg->sys.m) {
        cb_status("error: D must be %d x %d (outputs x inputs)",
                  cfg->sys.p, cfg->sys.m);
        return -1;
    }
    memcpy(cfg->sys.D, tmp, (size_t)(rows * cols) * sizeof(double));

    /* --- x0: exactly n values, any bracket shape --- */
    get_edit(IDC_EDIT_X0, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_N, &rows, &cols) != 0
        || rows * cols != cfg->sys.n) {
        cb_status("error: x0 needs exactly %d value(s), e.g. [0;0]", cfg->sys.n);
        return -1;
    }
    memcpy(cfg->x0, tmp, (size_t)cfg->sys.n * sizeof(double));

    /* --- u table: rows [t, u1..um], times non-decreasing --- */
    get_edit(IDC_EDIT_U, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp,
                              MAX_SIG_ROWS * (MAX_M + 1), &rows, &cols) != 0
        || cols != cfg->sys.m + 1 || rows < 1 || rows > MAX_SIG_ROWS) {
        cb_status("error: u table rows must be [t,u1..u%d] (=%d columns), "
                  "e.g. [0,0; 1,0; 1.001,1]", cfg->sys.m, cfg->sys.m + 1);
        return -1;
    }
    for (int r = 1; r < rows; r++)
        if (tmp[r * cols] < tmp[(r - 1) * cols]) {
            cb_status("error: u table times must be non-decreasing");
            return -1;
        }
    cfg->usig.rows = rows;
    cfg->usig.m = cfg->sys.m;
    for (int r = 0; r < rows; r++) {
        cfg->usig.t[r] = tmp[r * cols];
        for (int j = 0; j < cfg->sys.m; j++)
            cfg->usig.v[r][j] = tmp[r * cols + 1 + j];
    }

    /* --- solver selection + numeric settings --- */
    cfg->solver_idx = (int)SendMessage(CTL(IDC_COMBO_SOLVER), CB_GETCURSEL, 0, 0);
    if (cfg->solver_idx < 0 || cfg->solver_idx >= NUM_SOLVERS) {
        cb_status("error: pick a solver from the drop-down");
        return -1;
    }
    if (get_edit_double(IDC_EDIT_TSIM, &cfg->sim_time) != 0 || cfg->sim_time <= 0) {
        cb_status("error: simulation time must be a positive number");
        return -1;
    }
    if (get_edit_double(IDC_EDIT_DT, &cfg->dt) != 0 || cfg->dt <= 0) {
        cb_status("error: dt / initial step must be a positive number");
        return -1;
    }
    if (get_edit_double(IDC_EDIT_NTOL, &cfg->newton_tol) != 0 || cfg->newton_tol <= 0)
        cfg->newton_tol = 1e-8;                          /* quiet default */
    if (get_edit_int(IDC_EDIT_NITER, &cfg->newton_iter) != 0
        || cfg->newton_iter < 1 || cfg->newton_iter > 1000)
        cfg->newton_iter = 50;
    if (get_edit_double(IDC_EDIT_RTOL, &cfg->rtol) != 0 || cfg->rtol <= 0)
        cfg->rtol = 1e-6;
    if (get_edit_double(IDC_EDIT_ATOL, &cfg->atol) != 0 || cfg->atol <= 0)
        cfg->atol = 1e-9;

    cfg->hold = (SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED);
    return 0;
}

/* =============================================================================
 * 13. BUTTON CALLBACKS
 * ===========================================================================*/

/* STOP: raise the flag; the drivers poll it every step.                     */
static void cb_stop(void) {
    g_stop_requested = 1;
}

/* CLEAR: wipe live + held curves off the plot (ignored while running).     */
static void cb_clear(void) {
    if (g_running) return;
    free_live_run();
    clear_held_runs();
    g_draw_t = NULL;
    g_draw_y = NULL;
    g_draw_count = 0;
    cb_status("plot cleared");
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* RUN: input callbacks -> solver callback (function pointer) via the
 * matching driver -> output callbacks. Runs synchronously on the GUI
 * thread; the drivers pump messages so STOP/close stay responsive.         */
static void cb_run(void) {
    if (g_running) return;

    static RunConfig cfg;         /* static: referenced during the whole run */
    if (cb_collect_inputs(&cfg) != 0) return;
    const SolverEntry *solver = &SOLVER_TABLE[cfg.solver_idx];

    /* previous live run: overlay it if HOLD is checked, else discard        */
    if (cfg.hold) hold_live_run();
    else free_live_run();
    g_draw_t = NULL;
    g_draw_y = NULL;
    g_draw_count = 0;
    g_axis_t_end = axis_time_end(cfg.sim_time);

    /* solver state for this run                                             */
    SolverState st;
    memset(&st, 0, sizeof(st));
    st.sys = &cfg.sys;
    st.usig = &cfg.usig;
    st.dt = cfg.dt;
    st.newton_tol = cfg.newton_tol;
    st.newton_max_iter = cfg.newton_iter;
    st.rtol = cfg.rtol;
    st.atol = cfg.atol;
    st.h_min = fmax(1e-12, cfg.sim_time * 1e-9);
    st.h_max = cfg.sim_time / 2.0;

    RunLog log;
    memset(&log, 0, sizeof(log));
    log.p = cfg.sys.p;

    g_running = 1;
    g_stop_requested = 0;
    EnableWindow(CTL(IDC_BTN_RUN), FALSE);
    EnableWindow(CTL(IDC_BTN_STOP), TRUE);
    cb_status("running %s ...", solver->name);

    int rc = solver->adaptive
        ? drive_adaptive(solver->adaptive_fn, &st, cfg.x0, cfg.sim_time,
                          cfg.dt, &log)
        : drive_fixed(solver->fixed_fn, &st, cfg.x0, cfg.sim_time,
                       cfg.dt, &log);

    /* adopt the log as the live run and do the final repaint                */
    g_live_t = log.t;
    g_live_y = log.y;
    g_live_count = log.count;
    g_live_p = log.p;
    if (!g_window_closed)
        redraw_plot_now(g_live_t, g_live_y, g_live_count, g_live_p);

    /* status summary (final output values)                                  */
    if (log.count > 0) {
        char tail[256] = "";
        int last = log.count - 1;
        for (int i = 0; i < log.p && strlen(tail) < 200; i++) {
            char one[48];
            snprintf(one, sizeof(one), "  y%d=%.6g", i + 1,
                     log.y[last * log.p + i]);
            strncat(tail, one, sizeof(tail) - strlen(tail) - 1);
        }
        cb_status("%s | %d samples, t_end=%.6g s%s",
                  (rc == 1) ? "STOPPED" : (rc == 2) ? "sample cap hit" : "done",
                  log.count, log.t[last], tail);
    } else {
        cb_status("no samples logged");
    }

    g_running = 0;
    if (!g_window_closed) {
        EnableWindow(CTL(IDC_BTN_RUN), TRUE);
        EnableWindow(CTL(IDC_BTN_STOP), FALSE);
    }
}

/* =============================================================================
 * 14. WINDOW PROCEDURE, CONTROL CREATION, MAIN
 * ===========================================================================*/

/* window procedure: pure dispatcher to the callbacks above                  */
static LRESULT CALLBACK main_wnd_proc(HWND hwnd, UINT msg, WPARAM wp,
                                       LPARAM lp) {
    switch (msg) {
    case WM_COMMAND:
        switch (LOWORD(wp)) {
        case IDC_BTN_RUN:   cb_run();   return 0;
        case IDC_BTN_STOP:  cb_stop();  return 0;
        case IDC_BTN_CLEAR: cb_clear(); return 0;
        }
        return 0;

    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC hdc = BeginPaint(hwnd, &ps);
        RECT rc;
        GetClientRect(hwnd, &rc);
        int w = rc.right - rc.left, h = rc.bottom - rc.top;

        /* double-buffer the whole client area                               */
        HDC mem = CreateCompatibleDC(hdc);
        HBITMAP bmp = CreateCompatibleBitmap(hdc, w, h);
        HBITMAP old = (HBITMAP)SelectObject(mem, bmp);
        FillRect(mem, &rc, (HBRUSH)(COLOR_BTNFACE + 1));
        SelectObject(mem, GetStockObject(DEFAULT_GUI_FONT));
        cb_paint(mem, w, h);
        BitBlt(hdc, 0, 0, w, h, mem, 0, 0, SRCCOPY);
        SelectObject(mem, old);
        DeleteObject(bmp);
        DeleteDC(mem);
        EndPaint(hwnd, &ps);
        return 0;
    }

    case WM_SIZE:
        InvalidateRect(hwnd, NULL, FALSE);
        return 0;

    case WM_DESTROY:
        g_window_closed = 1;
        g_stop_requested = 1;     /* unblock a running simulation            */
        PostQuitMessage(0);
        return 0;
    }
    return DefWindowProc(hwnd, msg, wp, lp);
}

/* helper: create one child control with the standard GUI font              */
static HWND mk_ctl(const char *cls, const char *text, DWORD style,
                    int x, int y, int w, int h, int id) {
    HWND c = CreateWindowExA(0, cls, text, WS_CHILD | WS_VISIBLE | style,
                              x, y, w, h, g_hwnd, (HMENU)(INT_PTR)id,
                              GetModuleHandle(NULL), NULL);
    SendMessage(c, WM_SETFONT, (WPARAM)GetStockObject(DEFAULT_GUI_FONT), TRUE);
    if (id >= 200 && id < 232) g_ctl[id - 200] = c;
    return c;
}

/* build the control panel: labels + edits, combo, checkbox, buttons        */
static void create_controls(void) {
    int y = 10;
    const int lx = 10, lw = 78;       /* label x/width                       */
    const int ex = 92, ew = 256;      /* edit x/width                        */
    const int rh = 27;                /* row height                          */

    struct { const char *label; int id; const char *def; } rows[] = {
        { "A",          IDC_EDIT_A,   "[0,1;-2,-3]" },
        { "B",          IDC_EDIT_B,   "[0;1]" },
        { "C",          IDC_EDIT_C,   "[1,0]" },
        { "D",          IDC_EDIT_D,   "[0]" },
        { "x0",         IDC_EDIT_X0,  "[0;0]" },
        { "u table",    IDC_EDIT_U,   "[0,0; 1,0; 1.001,1]" },
    };
    for (int i = 0; i < 6; i++) {
        mk_ctl("STATIC", rows[i].label, SS_RIGHT, lx, y + 4, lw, 18, 0);
        mk_ctl("EDIT", rows[i].def,
               WS_BORDER | ES_AUTOHSCROLL, ex, y, ew, 22, rows[i].id);
        y += rh;
    }

    /* solver drop-down (fixed-step and adaptive families)                   */
    mk_ctl("STATIC", "solver", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND combo = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                         ex, y, ew, 320, IDC_COMBO_SOLVER);
    for (int i = 0; i < NUM_SOLVERS; i++)
        SendMessageA(combo, CB_ADDSTRING, 0, (LPARAM)SOLVER_TABLE[i].name);
    SendMessage(combo, CB_SETCURSEL, 3, 0);              /* default: RK4 */
    y += rh + 4;

    /* numeric settings                                                      */
    struct { const char *label; int id; const char *def; } nums[] = {
        { "sim time [s]",  IDC_EDIT_TSIM,  "10" },
        { "dt / h0 [s]",   IDC_EDIT_DT,    "0.01" },
        { "newton tol",    IDC_EDIT_NTOL,  "1e-8" },
        { "newton iters",  IDC_EDIT_NITER, "50" },
        { "rel tol",       IDC_EDIT_RTOL,  "1e-6" },
        { "abs tol",       IDC_EDIT_ATOL,  "1e-9" },
    };
    for (int i = 0; i < 6; i++) {
        mk_ctl("STATIC", nums[i].label, SS_RIGHT, lx, y + 4, lw, 18, 0);
        mk_ctl("EDIT", nums[i].def,
               WS_BORDER | ES_AUTOHSCROLL, ex, y, 120, 22, nums[i].id);
        y += rh;
    }

    /* hold checkbox + buttons                                               */
    mk_ctl("BUTTON", "Hold previous run (overlay)",
           BS_AUTOCHECKBOX, ex, y, ew, 22, IDC_CHECK_HOLD);
    y += rh + 4;

    mk_ctl("BUTTON", "RUN",   BS_PUSHBUTTON, ex,       y, 78, 30, IDC_BTN_RUN);
    mk_ctl("BUTTON", "STOP",  BS_PUSHBUTTON, ex + 88,  y, 78, 30, IDC_BTN_STOP);
    mk_ctl("BUTTON", "CLEAR", BS_PUSHBUTTON, ex + 176, y, 78, 30, IDC_BTN_CLEAR);
    EnableWindow(CTL(IDC_BTN_STOP), FALSE);
    y += 40;

    /* status area (read-only, multiline)                                    */
    mk_ctl("EDIT", "enter the system, pick a solver, press RUN",
           WS_BORDER | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL,
           lx, y, PANEL_W - 25, 110, IDC_STATUS);
}

/* main: register the class, build window + controls, run the message loop. */
int main(void) {
    WNDCLASSA wc = {0};
    wc.lpfnWndProc = main_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "OdeGuiMainWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName,
                              "LTI State-Space Simulator",
                              WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                              CW_USEDEFAULT, CW_USEDEFAULT, 1200, 700,
                              NULL, NULL, wc.hInstance, NULL);
    create_controls();
    ShowWindow(g_hwnd, SW_SHOW);
    UpdateWindow(g_hwnd);

    MSG msg;
    while (GetMessage(&msg, NULL, 0, 0)) {
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }

    free_live_run();
    clear_held_runs();
    return 0;
}
