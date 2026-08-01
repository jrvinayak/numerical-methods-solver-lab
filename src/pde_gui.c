/* =============================================================================
 * pde_gui.c
 *
 * GUI lab for LINEAR SECOND-ORDER PARTIAL DIFFERENTIAL EQUATIONS solved by
 * the FINITE DIFFERENCE METHOD.
 *
 * THE EQUATION - one general form, configured by its constant coefficients:
 *
 *      A u_tt + B u_t  =  C u_xx + D u_yy + E u_x + F u_y + G u + S(x,y,t)
 *
 * on the rectangle (x,y) in [0,Lx] x [0,Ly], time t in [0,Tend], with
 * Dirichlet boundary values (one expression per edge, may depend on x,y,t),
 * initial value u0(x,y) and - for wave-type problems - initial velocity
 * ut0(x,y). Setting coefficients to zero specializes the equation:
 *
 *      A=B=0, C=D=1, S=0        ->  LAPLACE equation      u_xx + u_yy = 0
 *      A=B=0, C=D=1, S=f        ->  POISSON equation      u_xx + u_yy = -f
 *      A=0, B=1, C=alpha (D=0)  ->  HEAT CONDUCTION       u_t = a u_xx
 *      A=1, C=c^2 (B=D=0)       ->  WAVE equation         u_tt = c^2 u_xx
 * plus anything in between (advection E,F; damping B with A; reaction G).
 * The PRESET drop-down fills the boxes for these classic cases.
 *
 * AUTOMATIC CLASSIFICATION - "based on coefficients" the app decides both
 * the marching scheme family and the plot type:
 *      time present?  (A!=0 or B!=0)      y present? (D!=0 or F!=0)
 *      -------------------------------------------------------------
 *      no  time, no  y : static 1D BVP     -> static curve u(x)
 *      no  time, yes y : elliptic 2D       -> static heatmap u(x,y)
 *      yes time, no  y : parabolic (A=0)   -> ANIMATED curve u(x,t)
 *                        or hyperbolic     (with time-quarter snapshots)
 *      yes time, yes y : 2D + time         -> ANIMATED heatmap u(x,y,t)
 *
 * SOLVERS (drop-down) + SETTINGS (tolerance, max sweeps, SOR omega, dt...)
 *   Static/elliptic (5-point stencil):
 *     - Jacobi iteration          (previous-sweep neighbours)
 *     - Gauss-Seidel iteration    (newest neighbours, ~2x faster)
 *     - SOR                       (over-relaxed Gauss-Seidel, fastest)
 *   Time marching:
 *     - Explicit (FTCS for parabolic / central-time leapfrog for wave);
 *       conditionally stable - the status line prints the stability number
 *     - Implicit Backward Euler   (1D parabolic only, tridiagonal/Thomas)
 *     - Crank-Nicolson            (1D parabolic only, order 2 in time)
 *
 * DISCRETIZATION (uniform mesh, central differences)
 *      u_xx ~ (u[i+1][j] - 2u[i][j] + u[i-1][j]) / hx^2      O(hx^2)
 *      u_x  ~ (u[i+1][j] - u[i-1][j]) / (2 hx)               O(hx^2)
 *      u_t  ~ (u^{n+1} - u^{n-1}) / (2 dt)   (leapfrog)      O(dt^2)
 *      u_tt ~ (u^{n+1} - 2u^n + u^{n-1}) / dt^2              O(dt^2)
 *
 * GUI - control panel on the left (coefficients, expressions typed with the
 * CALCULATOR KEYPAD, domain/grid/time boxes, solver + settings, HOLD (for
 * 1D curves), RUN / STOP / CLEAR, status report); embedded plot panel on
 * the right (auto-scaled curve plot for 1D, color heatmap for 2D, both
 * updated LIVE while the solver runs).
 *
 * PROGRAM STRUCTURE - same callback architecture as the sibling apps
 * (ode_gui.c etc.): main() only pumps messages; WM_COMMAND dispatches to
 * cb_run/cb_stop/cb_clear/cb_preset/cb_pad; WM_PAINT to cb_paint. The
 * long-running solvers execute on the GUI thread but pump messages every
 * few sweeps so STOP and window-close remain responsive. Every solver is a
 * plain C function that works on the grid arrays - no GUI code inside.
 *
 * FILE LAYOUT
 *   1. Constants, control IDs, globals
 *   2. Expression engine (compile once -> stack machine)
 *   3. Grid storage, curve-plot model, heatmap colormap
 *   4. Problem configuration (parse + classify)
 *   5. Spatial operator + boundary conditions
 *   6. Solvers: static iterations, explicit march, implicit 1D march
 *   7. Output callbacks (paint 1D / 2D, status)
 *   8. Button callbacks (run, stop, clear, preset, keypad)
 *   9. Window procedure + control creation + main
 *
 * Build:  gcc -std=c99 pde_gui.c -o pde_gui.exe -lgdi32 -luser32
 * ===========================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <windows.h>

/* =============================================================================
 * 1. CONSTANTS, CONTROL IDS, GLOBALS
 * ===========================================================================*/

#define PANEL_W  500
#define MAX_LINE 4096
#define MAX_NX   241              /* max grid nodes per direction            */
#define MAX_NY   241

#define MAX_PTS    600            /* 1D plot: points per curve               */
#define MAX_CURVES 6
#define MAX_HELD   4
#define MAX_SNAPS  5              /* t = 0, T/4, T/2, 3T/4, T                */

#define IDC_COMBO_PRESET 201
#define IDC_EDIT_CA      202      /* coefficient A (of u_tt)                 */
#define IDC_EDIT_CB      203      /* B (u_t)                                 */
#define IDC_EDIT_CC      204      /* C (u_xx)                                */
#define IDC_EDIT_CD      205      /* D (u_yy)                                */
#define IDC_EDIT_CE      206      /* E (u_x)                                 */
#define IDC_EDIT_CF      207      /* F (u_y)                                 */
#define IDC_EDIT_CG      208      /* G (u)                                   */
#define IDC_EDIT_S       209      /* source S(x,y,t)                         */
#define IDC_EDIT_U0      210      /* initial u(x,y,0)                        */
#define IDC_EDIT_UT0     211      /* initial velocity u_t(x,y,0)             */
#define IDC_EDIT_BCL     212      /* boundary x=0                            */
#define IDC_EDIT_BCR     213      /* boundary x=Lx                           */
#define IDC_EDIT_BCB     214      /* boundary y=0                            */
#define IDC_EDIT_BCT     215      /* boundary y=Ly                           */
#define IDC_EDIT_LX      216
#define IDC_EDIT_LY      217
#define IDC_EDIT_NX      218
#define IDC_EDIT_NY      219
#define IDC_EDIT_DT      220
#define IDC_EDIT_TEND    221
#define IDC_COMBO_SOLVER 222
#define IDC_EDIT_TOL     223
#define IDC_EDIT_MAXIT   224
#define IDC_EDIT_OMEGA   225
#define IDC_CHECK_HOLD   226
#define IDC_BTN_RUN      227
#define IDC_BTN_STOP     228
#define IDC_BTN_CLEAR    229
#define IDC_STATUS       230

#define IDC_PAD_BASE     700

static HWND g_hwnd = NULL;
static HWND g_ctl[32];
#define CTL(id) g_ctl[(id) - 200]
static HWND g_expr_target = NULL;

static volatile int g_stop_requested = 0;
static volatile int g_window_closed = 0;
static int g_running = 0;

enum { SV_EXPLICIT = 0, SV_BE = 1, SV_CN = 2,
       SV_JACOBI = 3, SV_SEIDEL = 4, SV_SOR = 5 };
static const char *SOLVER_NAMES[] = {
    "Time march | Explicit (FTCS / leapfrog)",
    "Time march | Implicit Backward Euler (1D parabolic)",
    "Time march | Crank-Nicolson (1D parabolic)",
    "Static | Jacobi iteration",
    "Static | Gauss-Seidel iteration",
    "Static | SOR (uses omega)",
};
#define NUM_SOLVERS 6

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150), RGB(0, 150, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

static int finite_d(double v) {
    return (v == v) && (v < 1e308) && (v > -1e308);
}

/* =============================================================================
 * 2. EXPRESSION ENGINE - identical to the sibling apps (see eq_gui.c for
 * the commented grammar): compile text once to postfix, evaluate with a
 * stack machine. Variables x, y, t are used here (z accepted, unused).
 * ===========================================================================*/

enum {
    EOP_NUM, EOP_X, EOP_Y, EOP_Z, EOP_T,
    EOP_ADD, EOP_SUB, EOP_MUL, EOP_DIV, EOP_POW, EOP_NEG,
    EOP_SIN, EOP_COS, EOP_TAN, EOP_ASIN, EOP_ACOS, EOP_ATAN,
    EOP_SINH, EOP_COSH, EOP_TANH,
    EOP_EXP, EOP_LN, EOP_LOG10, EOP_SQRT, EOP_ABS, EOP_SIGN,
    EOP_ATAN2, EOP_MAG, EOP_ANG
};

#define EXPR_MAX_OPS 256
typedef struct {
    int nops;
    unsigned char op[EXPR_MAX_OPS];
    double num[EXPR_MAX_OPS];
} Expr;

typedef struct {
    const char *s;
    int pos, err;
    char msg[128];
    Expr *e;
} EParser;

static const struct { const char *name; int op; int nargs; } FN_TABLE[] = {
    { "atan2", EOP_ATAN2, 2 }, { "log10", EOP_LOG10, 1 },
    { "asin",  EOP_ASIN,  1 }, { "acos",  EOP_ACOS,  1 },
    { "atan",  EOP_ATAN,  1 }, { "sinh",  EOP_SINH,  1 },
    { "cosh",  EOP_COSH,  1 }, { "tanh",  EOP_TANH,  1 },
    { "sqrt",  EOP_SQRT,  1 }, { "sign",  EOP_SIGN,  1 },
    { "sin",   EOP_SIN,   1 }, { "cos",   EOP_COS,   1 },
    { "tan",   EOP_TAN,   1 }, { "exp",   EOP_EXP,   1 },
    { "abs",   EOP_ABS,   1 }, { "mag",   EOP_MAG,   2 },
    { "ang",   EOP_ANG,   2 }, { "log",   EOP_LOG10, 1 },
    { "ln",    EOP_LN,    1 },
};
#define FN_TABLE_N ((int)(sizeof(FN_TABLE) / sizeof(FN_TABLE[0])))

static void ep_error(EParser *p, const char *fmt, ...) {
    if (p->err) return;
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(p->msg, sizeof(p->msg), fmt, ap);
    va_end(ap);
    p->err = 1;
}

static void ep_emit(EParser *p, int op, double v) {
    if (p->e->nops >= EXPR_MAX_OPS) { ep_error(p, "expression too long"); return; }
    p->e->op[p->e->nops] = (unsigned char)op;
    p->e->num[p->e->nops] = v;
    p->e->nops++;
}

static void ep_skip_ws(EParser *p) {
    while (p->s[p->pos] == ' ' || p->s[p->pos] == '\t') p->pos++;
}
static int ep_peek(EParser *p) { ep_skip_ws(p); return p->s[p->pos]; }

static void parse_expr(EParser *p);
static void parse_unary(EParser *p);

static void parse_atom(EParser *p) {
    ep_skip_ws(p);
    char c = p->s[p->pos];
    if (c == '(') {
        p->pos++;
        parse_expr(p);
        if (ep_peek(p) != ')') { ep_error(p, "missing ')'"); return; }
        p->pos++;
        return;
    }
    if (isdigit((unsigned char)c) || c == '.') {
        char *end;
        double v = strtod(&p->s[p->pos], &end);
        if (end == &p->s[p->pos]) { ep_error(p, "bad number"); return; }
        p->pos = (int)(end - p->s);
        ep_emit(p, EOP_NUM, v);
        return;
    }
    if (isalpha((unsigned char)c) || c == '_') {
        char name[16];
        int len = 0;
        while ((isalnum((unsigned char)p->s[p->pos]) || p->s[p->pos] == '_')
               && len < 15)
            name[len++] = (char)tolower((unsigned char)p->s[p->pos++]);
        name[len] = '\0';
        for (int i = 0; i < FN_TABLE_N; i++) {
            if (strcmp(name, FN_TABLE[i].name) != 0) continue;
            if (ep_peek(p) != '(') { ep_error(p, "%s needs '('", name); return; }
            p->pos++;
            parse_expr(p);
            if (FN_TABLE[i].nargs == 2) {
                if (ep_peek(p) != ',') { ep_error(p, "%s needs 2 args", name); return; }
                p->pos++;
                parse_expr(p);
            }
            if (ep_peek(p) != ')') { ep_error(p, "missing ')'"); return; }
            p->pos++;
            ep_emit(p, FN_TABLE[i].op, 0);
            return;
        }
        if (!strcmp(name, "pi")) { ep_emit(p, EOP_NUM, 3.14159265358979323846); return; }
        if (!strcmp(name, "e"))  { ep_emit(p, EOP_NUM, 2.71828182845904523536); return; }
        if (!strcmp(name, "x"))  { ep_emit(p, EOP_X, 0); return; }
        if (!strcmp(name, "y"))  { ep_emit(p, EOP_Y, 0); return; }
        if (!strcmp(name, "z"))  { ep_emit(p, EOP_Z, 0); return; }
        if (!strcmp(name, "t"))  { ep_emit(p, EOP_T, 0); return; }
        ep_error(p, "unknown name '%s'", name);
        return;
    }
    ep_error(p, "unexpected character '%c'", c ? c : '?');
}

static void parse_power(EParser *p) {
    parse_atom(p);
    if (!p->err && ep_peek(p) == '^') {
        p->pos++;
        parse_unary(p);
        ep_emit(p, EOP_POW, 0);
    }
}

static void parse_unary(EParser *p) {
    int c = ep_peek(p);
    if (c == '+') { p->pos++; parse_unary(p); return; }
    if (c == '-') { p->pos++; parse_unary(p); ep_emit(p, EOP_NEG, 0); return; }
    parse_power(p);
}

static void parse_term(EParser *p) {
    parse_unary(p);
    for (;;) {
        int c = ep_peek(p);
        if (p->err) return;
        if (c == '*') { p->pos++; parse_unary(p); ep_emit(p, EOP_MUL, 0); }
        else if (c == '/') { p->pos++; parse_unary(p); ep_emit(p, EOP_DIV, 0); }
        else return;
    }
}

static void parse_expr(EParser *p) {
    parse_term(p);
    for (;;) {
        int c = ep_peek(p);
        if (p->err) return;
        if (c == '+') { p->pos++; parse_term(p); ep_emit(p, EOP_ADD, 0); }
        else if (c == '-') { p->pos++; parse_term(p); ep_emit(p, EOP_SUB, 0); }
        else return;
    }
}

static int expr_compile(const char *src, Expr *e, char *errmsg, int errsize) {
    EParser p;
    memset(&p, 0, sizeof(p));
    p.s = src;
    p.e = e;
    e->nops = 0;
    ep_skip_ws(&p);
    if (p.s[p.pos] == '\0') { snprintf(errmsg, errsize, "empty expression"); return -1; }
    parse_expr(&p);
    if (!p.err && ep_peek(&p) != '\0')
        ep_error(&p, "unexpected text at '%s'", &p.s[p.pos]);
    if (p.err) { snprintf(errmsg, errsize, "%s", p.msg); return -1; }
    return 0;
}

static double expr_eval(const Expr *e, double x, double y, double z, double t) {
    double st[EXPR_MAX_OPS];
    int sp = 0;
    for (int i = 0; i < e->nops; i++) {
        double a, b;
        switch (e->op[i]) {
        case EOP_NUM: st[sp++] = e->num[i]; break;
        case EOP_X:   st[sp++] = x; break;
        case EOP_Y:   st[sp++] = y; break;
        case EOP_Z:   st[sp++] = z; break;
        case EOP_T:   st[sp++] = t; break;
        case EOP_ADD: sp--; st[sp-1] += st[sp]; break;
        case EOP_SUB: sp--; st[sp-1] -= st[sp]; break;
        case EOP_MUL: sp--; st[sp-1] *= st[sp]; break;
        case EOP_DIV: sp--; st[sp-1] /= st[sp]; break;
        case EOP_POW: sp--; st[sp-1] = pow(st[sp-1], st[sp]); break;
        case EOP_NEG: st[sp-1] = -st[sp-1]; break;
        case EOP_SIN: st[sp-1] = sin(st[sp-1]); break;
        case EOP_COS: st[sp-1] = cos(st[sp-1]); break;
        case EOP_TAN: st[sp-1] = tan(st[sp-1]); break;
        case EOP_ASIN: st[sp-1] = asin(st[sp-1]); break;
        case EOP_ACOS: st[sp-1] = acos(st[sp-1]); break;
        case EOP_ATAN: st[sp-1] = atan(st[sp-1]); break;
        case EOP_SINH: st[sp-1] = sinh(st[sp-1]); break;
        case EOP_COSH: st[sp-1] = cosh(st[sp-1]); break;
        case EOP_TANH: st[sp-1] = tanh(st[sp-1]); break;
        case EOP_EXP:  st[sp-1] = exp(st[sp-1]); break;
        case EOP_LN:   st[sp-1] = log(st[sp-1]); break;
        case EOP_LOG10: st[sp-1] = log10(st[sp-1]); break;
        case EOP_SQRT: st[sp-1] = sqrt(st[sp-1]); break;
        case EOP_ABS:  st[sp-1] = fabs(st[sp-1]); break;
        case EOP_SIGN: st[sp-1] = (st[sp-1] > 0) - (st[sp-1] < 0); break;
        case EOP_ATAN2: sp--; st[sp-1] = atan2(st[sp-1], st[sp]); break;
        case EOP_MAG:  sp--; a = st[sp-1]; b = st[sp];
                       st[sp-1] = sqrt(a*a + b*b); break;
        case EOP_ANG:  sp--; a = st[sp-1]; b = st[sp];
                       st[sp-1] = atan2(b, a); break;
        }
    }
    return (sp > 0) ? st[0] : 0.0;
}

/* =============================================================================
 * 3. GRID STORAGE, CURVE-PLOT MODEL, HEATMAP COLORMAP
 * ===========================================================================*/

/* three time levels of the field: u^{n-1}, u^n, u^{n+1}; [y][x] indexing    */
static double g_uprev[MAX_NY][MAX_NX];
static double g_ucurr[MAX_NY][MAX_NX];
static double g_unext[MAX_NY][MAX_NX];

/* what the paint callback shows                                             */
enum { PLOT_NONE = 0, PLOT_1D = 1, PLOT_2D = 2 };
static int g_plot_mode = PLOT_NONE;
static double g_cur_time = 0.0;    /* time stamp printed on the plot         */

/* 2D heatmap state: a snapshot of the field to draw + its extent            */
static double g_field[MAX_NY][MAX_NX];
static int g_fnx = 0, g_fny = 0;
static double g_fmin = 0.0, g_fmax = 1.0;
static unsigned int g_pix[MAX_NY * MAX_NX];       /* 32bpp DIB pixels        */

/* 1D curve model (same scheme as the sibling apps) + snapshot buffers       */
typedef struct {
    int n, marker;
    double x[MAX_PTS], y[MAX_PTS];
} Curve;
typedef struct {
    int ncurves;
    char xlabel[24], ylabel[48];
    Curve c[MAX_CURVES];
} PlotRun;

static PlotRun g_live;
static int g_have_live = 0;
static PlotRun g_held[MAX_HELD];
static int g_held_count = 0;

static double g_snap_u[MAX_SNAPS][MAX_NX];        /* time-quarter snapshots  */
static double g_snap_t[MAX_SNAPS];
static int g_snap_count = 0;

static void curve_add(PlotRun *r, int marker) {
    if (r->ncurves >= MAX_CURVES) return;
    r->c[r->ncurves].n = 0;
    r->c[r->ncurves].marker = marker;
    r->ncurves++;
}

static void curve_push(PlotRun *r, double x, double y) {
    Curve *c = &r->c[r->ncurves - 1];
    if (r->ncurves == 0 || c->n >= MAX_PTS) return;
    c->x[c->n] = x;
    c->y[c->n] = y;
    c->n++;
}

static void hold_live_run(void) {
    if (!g_have_live) return;
    if (g_held_count == MAX_HELD) {
        memmove(&g_held[0], &g_held[1],
                (size_t)(MAX_HELD - 1) * sizeof(PlotRun));
        g_held_count--;
    }
    g_held[g_held_count++] = g_live;
    g_have_live = 0;
}

/* jet-like colormap: 0 -> blue, 0.25 -> cyan, 0.5 -> green, 0.75 -> yellow,
 * 1 -> red; returns 0x00RRGGBB for the DIB                                  */
static unsigned int colormap(double v) {
    if (v < 0) v = 0;
    if (v > 1) v = 1;
    double r, g, b;
    if (v < 0.25)      { r = 0;             g = 4 * v;         b = 1; }
    else if (v < 0.5)  { r = 0;             g = 1;             b = 1 - 4*(v-0.25); }
    else if (v < 0.75) { r = 4 * (v - 0.5); g = 1;             b = 0; }
    else               { r = 1;             g = 1 - 4*(v-0.75); b = 0; }
    return ((unsigned int)(r * 255) << 16)
         | ((unsigned int)(g * 255) << 8)
         |  (unsigned int)(b * 255);
}

/* =============================================================================
 * 4. PROBLEM CONFIGURATION - parse + classify
 * ===========================================================================*/
typedef struct {
    double A, B, C, D, E, F, G;   /* the PDE coefficients                    */
    Expr S, u0, ut0, bcL, bcR, bcB, bcT;
    double Lx, Ly, dt, Tend;
    int nx, ny;
    int solver;
    double tol, omega;
    int maxit;
    /* derived classification */
    int has_time;                 /* A or B nonzero                          */
    int has_y;                    /* D or F nonzero                          */
    int is_wave;                    /* A nonzero -> second time derivative     */
    double hx, hy;
} PdeConfig;

static PdeConfig g_cfg;           /* config of the currently displayed run   */

static const char *get_edit(int id, char *buf, int size) {
    GetWindowTextA(CTL(id), buf, size);
    return buf;
}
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

static void cb_status(const char *fmt, ...);      /* fwd decl                */

static int compile_edit(int id, Expr *e, const char *what) {
    char text[MAX_LINE], err[256];
    get_edit(id, text, sizeof(text));
    if (expr_compile(text, e, err, sizeof(err)) != 0) {
        cb_status("error in %s: %s", what, err);
        return -1;
    }
    return 0;
}

/* read every control into cfg, derive the classification, sanity-check     */
static int collect_config(PdeConfig *c) {
    if (get_edit_double(IDC_EDIT_CA, &c->A) != 0 ||
        get_edit_double(IDC_EDIT_CB, &c->B) != 0 ||
        get_edit_double(IDC_EDIT_CC, &c->C) != 0 ||
        get_edit_double(IDC_EDIT_CD, &c->D) != 0 ||
        get_edit_double(IDC_EDIT_CE, &c->E) != 0 ||
        get_edit_double(IDC_EDIT_CF, &c->F) != 0 ||
        get_edit_double(IDC_EDIT_CG, &c->G) != 0) {
        cb_status("error: all coefficients A..G must be numbers");
        return -1;
    }
    if (compile_edit(IDC_EDIT_S,   &c->S,   "S(x,y,t)") != 0) return -1;
    if (compile_edit(IDC_EDIT_U0,  &c->u0,  "u0(x,y)") != 0)  return -1;
    if (compile_edit(IDC_EDIT_UT0, &c->ut0, "ut0(x,y)") != 0) return -1;
    if (compile_edit(IDC_EDIT_BCL, &c->bcL, "BC x=0") != 0)   return -1;
    if (compile_edit(IDC_EDIT_BCR, &c->bcR, "BC x=Lx") != 0)  return -1;
    if (compile_edit(IDC_EDIT_BCB, &c->bcB, "BC y=0") != 0)   return -1;
    if (compile_edit(IDC_EDIT_BCT, &c->bcT, "BC y=Ly") != 0)  return -1;

    if (get_edit_double(IDC_EDIT_LX, &c->Lx) != 0 || c->Lx <= 0) {
        cb_status("error: Lx must be positive"); return -1;
    }
    if (get_edit_double(IDC_EDIT_LY, &c->Ly) != 0 || c->Ly <= 0) c->Ly = 1.0;
    if (get_edit_int(IDC_EDIT_NX, &c->nx) != 0 || c->nx < 3) c->nx = 51;
    if (c->nx > MAX_NX) c->nx = MAX_NX;
    if (get_edit_int(IDC_EDIT_NY, &c->ny) != 0 || c->ny < 3) c->ny = 51;
    if (c->ny > MAX_NY) c->ny = MAX_NY;
    if (get_edit_double(IDC_EDIT_DT, &c->dt) != 0 || c->dt <= 0) c->dt = 0.001;
    if (get_edit_double(IDC_EDIT_TEND, &c->Tend) != 0 || c->Tend <= 0) c->Tend = 1.0;
    if (get_edit_double(IDC_EDIT_TOL, &c->tol) != 0 || c->tol <= 0) c->tol = 1e-6;
    if (get_edit_int(IDC_EDIT_MAXIT, &c->maxit) != 0 || c->maxit < 1) c->maxit = 5000;
    if (get_edit_double(IDC_EDIT_OMEGA, &c->omega) != 0
        || c->omega <= 0 || c->omega >= 2) c->omega = 1.8;
    c->solver = (int)SendMessage(CTL(IDC_COMBO_SOLVER), CB_GETCURSEL, 0, 0);
    if (c->solver < 0) { cb_status("error: pick a solver"); return -1; }

    /* ---- classification "based on coefficients" ---- */
    c->has_time = (c->A != 0.0 || c->B != 0.0);
    c->has_y    = (c->D != 0.0 || c->F != 0.0);
    c->is_wave    = (c->A != 0.0);
    if (!c->has_y) c->ny = 1;                     /* collapse the y axis     */
    if (c->C == 0.0 && !c->has_y) {
        cb_status("error: C (u_xx) and D (u_yy) are both zero - nothing to "
                  "solve in space");
        return -1;
    }
    c->hx = c->Lx / (c->nx - 1);
    c->hy = (c->ny > 1) ? c->Ly / (c->ny - 1) : 1.0;

    /* ---- solver/problem compatibility ---- */
    int is_static_solver = (c->solver >= SV_JACOBI);
    if (c->has_time && is_static_solver) {
        cb_status("error: the equation HAS time terms (A or B nonzero) - "
                  "pick a Time march solver");
        return -1;
    }
    if (!c->has_time && !is_static_solver) {
        cb_status("error: the equation has NO time terms - pick a Static "
                  "(Jacobi / Gauss-Seidel / SOR) solver");
        return -1;
    }
    if ((c->solver == SV_BE || c->solver == SV_CN)
        && (c->is_wave || c->has_y)) {
        cb_status("error: implicit BE / Crank-Nicolson are implemented for "
                  "1D PARABOLIC problems only (A=0, D=F=0)");
        return -1;
    }
    return 0;
}

/* =============================================================================
 * 5. SPATIAL OPERATOR + BOUNDARY CONDITIONS
 * ===========================================================================*/

/* L(u) at interior node (i,j): the whole right-hand side spatial part
 *     C u_xx + D u_yy + E u_x + F u_y + G u
 * with central differences (see header). y terms are skipped in 1D.        */
static double spatial_L(const PdeConfig *c, double (*u)[MAX_NX],
                         int i, int j) {
    double uP = u[j][i];
    double uE = u[j][i + 1], uW = u[j][i - 1];
    double L = c->C * (uE - 2.0 * uP + uW) / (c->hx * c->hx)
             + c->E * (uE - uW) / (2.0 * c->hx)
             + c->G * uP;
    if (c->has_y) {
        double uN = u[j + 1][i], uS = u[j - 1][i];
        L += c->D * (uN - 2.0 * uP + uS) / (c->hy * c->hy)
           + c->F * (uN - uS) / (2.0 * c->hy);
    }
    return L;
}

/* impose the Dirichlet boundary values at time t on the edges of 'u'       */
static void apply_bc(const PdeConfig *c, double (*u)[MAX_NX], double t) {
    for (int j = 0; j < c->ny; j++) {
        double yy = j * c->hy;
        u[j][0]         = expr_eval(&c->bcL, 0.0,   yy, 0, t);
        u[j][c->nx - 1] = expr_eval(&c->bcR, c->Lx, yy, 0, t);
    }
    if (c->has_y) {
        for (int i = 0; i < c->nx; i++) {
            double xx = i * c->hx;
            u[0][i]         = expr_eval(&c->bcB, xx, 0.0,   0, t);
            u[c->ny - 1][i] = expr_eval(&c->bcT, xx, c->Ly, 0, t);
        }
    }
}

/* =============================================================================
 * 6. GUI PLUMBING USED BY THE SOLVERS (live redraws) - declared before the
 * solvers because they call it between sweeps/steps.
 * ===========================================================================*/
static void pump_messages_nonblocking(void) {
    MSG msg;
    while (PeekMessage(&msg, NULL, 0, 0, PM_REMOVE)) {
        if (msg.message == WM_QUIT) {
            g_window_closed = 1;
            PostQuitMessage(0);
            return;
        }
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }
}

/* copy the current field into the display snapshot and repaint             */
static void publish_field(const PdeConfig *c, double (*u)[MAX_NX], double t) {
    g_cur_time = t;
    if (c->has_y) {                               /* 2D -> heatmap           */
        g_plot_mode = PLOT_2D;
        g_fnx = c->nx;
        g_fny = c->ny;
        g_fmin = 1e300; g_fmax = -1e300;
        for (int j = 0; j < c->ny; j++)
            for (int i = 0; i < c->nx; i++) {
                double v = u[j][i];
                g_field[j][i] = v;
                if (finite_d(v)) {
                    if (v < g_fmin) g_fmin = v;
                    if (v > g_fmax) g_fmax = v;
                }
            }
        if (g_fmin > g_fmax) { g_fmin = 0; g_fmax = 1; }
        if (g_fmax - g_fmin < 1e-12) g_fmax = g_fmin + 1e-12;
    } else {                                      /* 1D -> curves            */
        g_plot_mode = PLOT_1D;
        memset(&g_live, 0, sizeof(g_live));
        snprintf(g_live.xlabel, sizeof(g_live.xlabel), "x");
        snprintf(g_live.ylabel, sizeof(g_live.ylabel), "u(x)  t=%.4g", t);
        for (int s = 0; s < g_snap_count; s++) {  /* time-quarter snapshots  */
            curve_add(&g_live, 0);
            for (int i = 0; i < c->nx; i++)
                curve_push(&g_live, i * c->hx, g_snap_u[s][i]);
        }
        curve_add(&g_live, 0);                    /* current profile on top  */
        for (int i = 0; i < c->nx; i++)
            curve_push(&g_live, i * c->hx, u[0][i]);
        g_have_live = 1;
    }
    if (!g_window_closed) {
        InvalidateRect(g_hwnd, NULL, FALSE);
        UpdateWindow(g_hwnd);
        pump_messages_nonblocking();
    }
}

/* record a 1D snapshot (used at t = 0, T/4, T/2, 3T/4, T)                   */
static void record_snapshot(const PdeConfig *c, double (*u)[MAX_NX],
                             double t) {
    if (c->has_y || g_snap_count >= MAX_SNAPS) return;
    for (int i = 0; i < c->nx; i++) g_snap_u[g_snap_count][i] = u[0][i];
    g_snap_t[g_snap_count] = t;
    g_snap_count++;
}

/* =============================================================================
 * 7. SOLVERS
 * ===========================================================================*/

/* ---------------------------------------------------------------------------
 * STATIC (ELLIPTIC) ITERATIONS: Jacobi / Gauss-Seidel / SOR
 *
 * With no time terms the equation is  0 = C u_xx + D u_yy + E u_x + F u_y
 * + G u + S. Substituting the central differences and solving each stencil
 * for its centre value gives the update
 *      u_P = -( aE u_E + aW u_W + aN u_N + aS u_S + S ) / aP
 * with  aE = C/hx^2 + E/2hx   aW = C/hx^2 - E/2hx
 *       aN = D/hy^2 + F/2hy   aS = D/hy^2 - F/2hy
 *       aP = -2C/hx^2 - 2D/hy^2 + G
 *  - JACOBI       reads all neighbours from the PREVIOUS sweep,
 *  - GAUSS-SEIDEL reads the newest values in place (~2x faster),
 *  - SOR          extrapolates the Gauss-Seidel move by omega in (1,2);
 *                 the optimum omega approaches 2/(1+sin(pi h)) on fine
 *                 Laplace grids - 1.8 is a good general default.
 * Convergence requires |aP| >= sum |a_nb| (diagonal dominance) - satisfied
 * by Laplace/Poisson-type coefficients (C,D > 0, G <= 0).
 * Returns the number of sweeps; *final_change = last max |du|.             */
static int solve_static(const PdeConfig *c, double (*u)[MAX_NX],
                         double *final_change) {
    double aE = c->C / (c->hx * c->hx) + c->E / (2.0 * c->hx);
    double aW = c->C / (c->hx * c->hx) - c->E / (2.0 * c->hx);
    double aN = c->has_y ? c->D / (c->hy * c->hy) + c->F / (2.0 * c->hy) : 0;
    double aS = c->has_y ? c->D / (c->hy * c->hy) - c->F / (2.0 * c->hy) : 0;
    double aP = -2.0 * c->C / (c->hx * c->hx)
                - (c->has_y ? 2.0 * c->D / (c->hy * c->hy) : 0.0) + c->G;
    int jlo = c->has_y ? 1 : 0, jhi = c->has_y ? c->ny - 2 : 0;

    /* start from u0 with boundary values imposed                            */
    for (int j = 0; j < c->ny; j++)
        for (int i = 0; i < c->nx; i++)
            u[j][i] = expr_eval(&c->u0, i * c->hx, j * c->hy, 0, 0);
    apply_bc(c, u, 0.0);

    int sweep;
    double change = 0.0;
    for (sweep = 1; sweep <= c->maxit; sweep++) {
        change = 0.0;
        if (c->solver == SV_JACOBI)               /* frozen previous sweep   */
            memcpy(g_uprev, u, sizeof(g_uprev));
        for (int j = jlo; j <= jhi; j++) {
            for (int i = 1; i < c->nx - 1; i++) {
                double (*src)[MAX_NX] =
                    (c->solver == SV_JACOBI) ? g_uprev : u;
                double S = expr_eval(&c->S, i * c->hx, j * c->hy, 0, 0);
                double nb = aE * src[j][i+1] + aW * src[j][i-1] + S;
                if (c->has_y)
                    nb += aN * src[j+1][i] + aS * src[j-1][i];
                double u_gs = -nb / aP;
                double u_new = (c->solver == SV_SOR)
                    ? (1.0 - c->omega) * u[j][i] + c->omega * u_gs
                    : u_gs;
                double d = fabs(u_new - u[j][i]);
                if (d > change) change = d;
                u[j][i] = u_new;
            }
        }
        if (sweep % 25 == 0) {                    /* live convergence view   */
            publish_field(c, u, 0.0);
            if (g_stop_requested || g_window_closed) break;
        }
        if (change < c->tol) break;
        if (!finite_d(change) || change > 1e12) break;   /* divergence      */
    }
    *final_change = change;
    return (sweep > c->maxit) ? c->maxit : sweep;
}

/* ---------------------------------------------------------------------------
 * EXPLICIT TIME MARCH - one routine covers parabolic AND hyperbolic.
 *
 * PARABOLIC (A=0, B!=0): forward-time central-space (FTCS)
 *      u^{n+1} = u^n + (dt/B) ( L(u^n) + S )
 *   stable for  r = C dt / (B hx^2) <= 1/2   (plus the analogous y limit).
 *
 * HYPERBOLIC (A!=0): central differences in time for BOTH u_tt and u_t
 * (leapfrog); collecting u^{n+1} terms of
 *      A u_tt + B u_t = L(u) + S
 * gives
 *      (A/dt^2 + B/2dt) u^{n+1} = L(u^n) + S + (2A/dt^2) u^n
 *                                  - (A/dt^2 - B/2dt) u^{n-1}
 *   stable for the CFL condition  sqrt(C/A) dt / hx <= 1  (undamped 1D).
 *   STARTUP: u^{-1} = u^0 - dt ut0 + dt^2/2 u_tt(0) (Taylor), with
 *   u_tt(0) = (L(u^0) + S - B ut0)/A, so the first leapfrog step is O(dt^2).
 * ---------------------------------------------------------------------------*/
static int march_explicit(const PdeConfig *c) {
    int jlo = c->has_y ? 1 : 0, jhi = c->has_y ? c->ny - 2 : 0;
    int steps = (int)(c->Tend / c->dt + 0.5);
    int redraw_every = steps / 150;
    if (redraw_every < 1) redraw_every = 1;

    /* initial conditions                                                    */
    for (int j = 0; j < c->ny; j++)
        for (int i = 0; i < c->nx; i++)
            g_ucurr[j][i] = expr_eval(&c->u0, i * c->hx, j * c->hy, 0, 0);
    apply_bc(c, g_ucurr, 0.0);

    if (c->is_wave) {                               /* Taylor startup u^{-1}   */
        for (int j = 0; j < c->ny; j++)
            for (int i = 0; i < c->nx; i++)
                g_uprev[j][i] = g_ucurr[j][i];
        for (int j = jlo; j <= jhi; j++)
            for (int i = 1; i < c->nx - 1; i++) {
                double v0 = expr_eval(&c->ut0, i * c->hx, j * c->hy, 0, 0);
                double S0 = expr_eval(&c->S, i * c->hx, j * c->hy, 0, 0);
                double utt0 = (spatial_L(c, g_ucurr, i, j) + S0
                               - c->B * v0) / c->A;
                g_uprev[j][i] = g_ucurr[j][i] - c->dt * v0
                                + 0.5 * c->dt * c->dt * utt0;
            }
    }

    record_snapshot(c, g_ucurr, 0.0);
    publish_field(c, g_ucurr, 0.0);
    int next_snap = 1;                            /* quarter marks 1..4      */

    for (int n = 0; n < steps; n++) {
        double t = n * c->dt, t1 = (n + 1) * c->dt;

        for (int j = jlo; j <= jhi; j++)
            for (int i = 1; i < c->nx - 1; i++) {
                double S = expr_eval(&c->S, i * c->hx, j * c->hy, 0, t);
                double L = spatial_L(c, g_ucurr, i, j) + S;
                if (c->is_wave) {
                    double c1 = c->A / (c->dt * c->dt) + c->B / (2.0 * c->dt);
                    double c2 = 2.0 * c->A / (c->dt * c->dt);
                    double c3 = c->A / (c->dt * c->dt) - c->B / (2.0 * c->dt);
                    g_unext[j][i] = (L + c2 * g_ucurr[j][i]
                                     - c3 * g_uprev[j][i]) / c1;
                } else {
                    g_unext[j][i] = g_ucurr[j][i] + c->dt / c->B * L;
                }
            }
        apply_bc(c, g_unext, t1);

        /* rotate the time levels                                            */
        memcpy(g_uprev, g_ucurr, sizeof(g_uprev));
        memcpy(g_ucurr, g_unext, sizeof(g_ucurr));

        if (next_snap <= 4 && t1 >= 0.25 * next_snap * c->Tend - 1e-12) {
            record_snapshot(c, g_ucurr, t1);
            next_snap++;
        }
        if ((n + 1) % redraw_every == 0 || n == steps - 1) {
            publish_field(c, g_ucurr, t1);
            Sleep(2);
            if (g_stop_requested || g_window_closed) return 1;
        }
        pump_messages_nonblocking();
        if (g_stop_requested || g_window_closed) return 1;
    }
    return 0;
}

/* ---------------------------------------------------------------------------
 * IMPLICIT 1D PARABOLIC MARCH: theta scheme, theta = 1 -> Backward Euler,
 * theta = 1/2 -> Crank-Nicolson. Both are UNCONDITIONALLY stable so dt can
 * be much larger than the FTCS limit (accuracy still needs a sane dt).
 *
 * Discretize  B u_t = L u + S  between t_n and t_{n+1}:
 *      (B/dt) (u^{n+1} - u^n) = theta L u^{n+1} + (1-theta) L u^n + S
 * L is tridiagonal (lo/di/up below), so each step is one THOMAS solve:
 *      lo = C/hx^2 - E/2hx,  di = -2C/hx^2 + G,  up = C/hx^2 + E/2hx
 * Boundary rows are replaced by identity rows carrying the Dirichlet value.
 * ---------------------------------------------------------------------------*/
static int march_implicit_1d(const PdeConfig *c, double theta) {
    int nx = c->nx;
    int steps = (int)(c->Tend / c->dt + 0.5);
    int redraw_every = steps / 150;
    if (redraw_every < 1) redraw_every = 1;

    double lo = c->C / (c->hx * c->hx) - c->E / (2.0 * c->hx);
    double di = -2.0 * c->C / (c->hx * c->hx) + c->G;
    double up = c->C / (c->hx * c->hx) + c->E / (2.0 * c->hx);
    double bdt = c->B / c->dt;

    static double a[MAX_NX], b[MAX_NX], cc[MAX_NX], d[MAX_NX];

    for (int i = 0; i < nx; i++)
        g_ucurr[0][i] = expr_eval(&c->u0, i * c->hx, 0, 0, 0);
    apply_bc(c, g_ucurr, 0.0);
    record_snapshot(c, g_ucurr, 0.0);
    publish_field(c, g_ucurr, 0.0);
    int next_snap = 1;

    for (int n = 0; n < steps; n++) {
        double t = n * c->dt, t1 = (n + 1) * c->dt;

        /* assemble  (B/dt - theta L) u^{n+1} = (B/dt + (1-theta) L) u^n + S */
        for (int i = 1; i < nx - 1; i++) {
            double Lu = lo * g_ucurr[0][i-1] + di * g_ucurr[0][i]
                        + up * g_ucurr[0][i+1];
            double S = expr_eval(&c->S, i * c->hx, 0, 0, t + theta * c->dt);
            a[i]  = -theta * lo;
            b[i]  = bdt - theta * di;
            cc[i] = -theta * up;
            d[i]  = bdt * g_ucurr[0][i] + (1.0 - theta) * Lu + S;
        }
        a[0] = 0; b[0] = 1; cc[0] = 0;            /* Dirichlet rows          */
        d[0] = expr_eval(&c->bcL, 0, 0, 0, t1);
        a[nx-1] = 0; b[nx-1] = 1; cc[nx-1] = 0;
        d[nx-1] = expr_eval(&c->bcR, c->Lx, 0, 0, t1);

        /* Thomas algorithm (tridiagonal Gaussian elimination, O(nx))        */
        for (int i = 1; i < nx; i++) {
            double m = a[i] / b[i-1];
            b[i] -= m * cc[i-1];
            d[i] -= m * d[i-1];
        }
        g_ucurr[0][nx-1] = d[nx-1] / b[nx-1];
        for (int i = nx - 2; i >= 0; i--)
            g_ucurr[0][i] = (d[i] - cc[i] * g_ucurr[0][i+1]) / b[i];

        if (next_snap <= 4 && t1 >= 0.25 * next_snap * c->Tend - 1e-12) {
            record_snapshot(c, g_ucurr, t1);
            next_snap++;
        }
        if ((n + 1) % redraw_every == 0 || n == steps - 1) {
            publish_field(c, g_ucurr, t1);
            Sleep(2);
            if (g_stop_requested || g_window_closed) return 1;
        }
        pump_messages_nonblocking();
        if (g_stop_requested || g_window_closed) return 1;
    }
    return 0;
}

/* =============================================================================
 * 8. OUTPUT CALLBACKS - status + the two painters (curves / heatmap)
 * ===========================================================================*/

static void cb_status(const char *fmt, ...) {
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    SetWindowTextA(CTL(IDC_STATUS), buf);
}

static void sappend(char *dst, int size, const char *fmt, ...) {
    va_list ap;
    size_t len = strlen(dst);
    if (len + 1 >= (size_t)size) return;
    va_start(ap, fmt);
    vsnprintf(dst + len, (size_t)size - len, fmt, ap);
    va_end(ap);
}

static void draw_run(HDC hdc, const PlotRun *run, int color_base, int run_no,
                      int ml, int mt, int pw, int ph,
                      double x0, double x1, double y0, double y1,
                      int legend_x, int *legend_row) {
    char buf[32];
    for (int ci = 0; ci < run->ncurves; ci++) {
        const Curve *c = &run->c[ci];
        COLORREF col = PLOT_PALETTE[(color_base + ci) % PLOT_PALETTE_N];
        HPEN pen = CreatePen(PS_SOLID, 2, col);
        HPEN old = (HPEN)SelectObject(hdc, pen);
        int started = 0;
        for (int i = 0; i < c->n; i++) {
            if (!finite_d(c->x[i]) || !finite_d(c->y[i])) { started = 0; continue; }
            int px = ml + (int)((c->x[i] - x0) / (x1 - x0) * pw);
            int py = mt + (int)((y1 - c->y[i]) / (y1 - y0) * ph);
            if (!started) { MoveToEx(hdc, px, py, NULL); started = 1; }
            else LineTo(hdc, px, py);
        }
        SelectObject(hdc, old);
        DeleteObject(pen);

        int ly = mt + (*legend_row) * 18;
        (*legend_row)++;
        HPEN lpen = CreatePen(PS_SOLID, 3, col);
        HPEN lprev = (HPEN)SelectObject(hdc, lpen);
        MoveToEx(hdc, legend_x, ly + 6, NULL);
        LineTo(hdc, legend_x + 20, ly + 6);
        SelectObject(hdc, lprev);
        DeleteObject(lpen);
        snprintf(buf, sizeof(buf), "r%d c%d", run_no, ci + 1);
        TextOutA(hdc, legend_x + 24, ly, buf, (int)strlen(buf));
    }
}

/* 1D painter: auto-scaled curve plot (snapshots + current profile)          */
static void paint_1d(HDC hdc, int px, int py, int panel_w, int panel_h) {
    if (!g_have_live && g_held_count == 0) return;

    int ml = px + 64, mt = py + 20;
    int legend_w = 76;
    int pw = panel_w - 64 - legend_w - 20;
    int ph = panel_h - 20 - 38;
    int legend_x = ml + pw + 10;
    if (pw < 40 || ph < 40) return;

    double x0 = 0, x1 = 0, y0 = 0, y1 = 0;
    int first = 1;
    for (int r = -1; r < g_held_count; r++) {
        const PlotRun *run = (r < 0) ? (g_have_live ? &g_live : NULL)
                                     : &g_held[r];
        if (!run) continue;
        for (int ci = 0; ci < run->ncurves; ci++)
            for (int i = 0; i < run->c[ci].n; i++) {
                double vx = run->c[ci].x[i], vy = run->c[ci].y[i];
                if (!finite_d(vx) || !finite_d(vy)) continue;
                if (first) { x0 = x1 = vx; y0 = y1 = vy; first = 0; }
                if (vx < x0) x0 = vx;
                if (vx > x1) x1 = vx;
                if (vy < y0) y0 = vy;
                if (vy > y1) y1 = vy;
            }
    }
    if (first) return;
    if (fabs(x1 - x0) < 1e-12) { x0 -= 1.0; x1 += 1.0; }
    if (fabs(y1 - y0) < 1e-12) { y0 -= 1.0; y1 += 1.0; }
    double xm = 0.05 * (x1 - x0), ym = 0.05 * (y1 - y0);
    x0 -= xm; x1 += xm; y0 -= ym; y1 += ym;

    HPEN axis = CreatePen(PS_SOLID, 1, RGB(0, 0, 0));
    HPEN olda = (HPEN)SelectObject(hdc, axis);
    MoveToEx(hdc, ml, mt, NULL);
    LineTo(hdc, ml, mt + ph);
    LineTo(hdc, ml + pw, mt + ph);
    SelectObject(hdc, olda);
    DeleteObject(axis);

    HPEN zero = CreatePen(PS_DOT, 1, RGB(140, 140, 140));
    HPEN oldz = (HPEN)SelectObject(hdc, zero);
    if (y0 < 0 && y1 > 0) {
        int zy = mt + (int)((y1 - 0.0) / (y1 - y0) * ph);
        MoveToEx(hdc, ml, zy, NULL);
        LineTo(hdc, ml + pw, zy);
    }
    SelectObject(hdc, oldz);
    DeleteObject(zero);

    char buf[64];
    SetBkMode(hdc, TRANSPARENT);
    snprintf(buf, sizeof(buf), "%.4g", y1);
    TextOutA(hdc, px + 4, mt - 7, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", y0);
    TextOutA(hdc, px + 4, mt + ph - 8, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", x0);
    TextOutA(hdc, ml - 10, mt + ph + 8, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", x1);
    TextOutA(hdc, ml + pw - 40, mt + ph + 8, buf, (int)strlen(buf));
    const PlotRun *cap = g_have_live ? &g_live
                        : (g_held_count ? &g_held[g_held_count - 1] : NULL);
    if (cap) {
        TextOutA(hdc, ml + pw / 2 - 30, mt + ph + 8,
                 cap->xlabel, (int)strlen(cap->xlabel));
        TextOutA(hdc, px + 6, py + 2, cap->ylabel, (int)strlen(cap->ylabel));
    }

    int legend_row = 0;
    for (int r = 0; r < g_held_count; r++)
        draw_run(hdc, &g_held[r], r, r + 1, ml, mt, pw, ph,
                 x0, x1, y0, y1, legend_x, &legend_row);
    if (g_have_live)
        draw_run(hdc, &g_live, g_held_count, g_held_count + 1, ml, mt, pw, ph,
                 x0, x1, y0, y1, legend_x, &legend_row);
}

/* 2D painter: field -> jet colormap -> DIB -> StretchDIBits + colorbar.
 * The DIB is bottom-up (positive biHeight), so pixel row j maps directly to
 * grid row j with y increasing upward - exactly what we want.               */
static void paint_2d(HDC hdc, int px, int py, int panel_w, int panel_h) {
    if (g_fnx < 2 || g_fny < 2) return;

    int ml = px + 50, mt = py + 26;
    int pw = panel_w - 50 - 70, ph = panel_h - 26 - 40;
    if (pw < 40 || ph < 40) return;

    for (int j = 0; j < g_fny; j++)               /* field -> pixels         */
        for (int i = 0; i < g_fnx; i++) {
            double v = (g_field[j][i] - g_fmin) / (g_fmax - g_fmin);
            if (!finite_d(v)) v = 0.0;
            g_pix[j * g_fnx + i] = colormap(v);
        }

    BITMAPINFO bmi;
    memset(&bmi, 0, sizeof(bmi));
    bmi.bmiHeader.biSize = sizeof(BITMAPINFOHEADER);
    bmi.bmiHeader.biWidth = g_fnx;
    bmi.bmiHeader.biHeight = g_fny;               /* bottom-up = y upward    */
    bmi.bmiHeader.biPlanes = 1;
    bmi.bmiHeader.biBitCount = 32;
    bmi.bmiHeader.biCompression = BI_RGB;
    SetStretchBltMode(hdc, COLORONCOLOR);
    StretchDIBits(hdc, ml, mt, pw, ph, 0, 0, g_fnx, g_fny,
                  g_pix, &bmi, DIB_RGB_COLORS, SRCCOPY);

    /* colorbar: 1 x 64 gradient DIB stretched into a strip                  */
    static unsigned int bar[64];
    for (int k = 0; k < 64; k++) bar[k] = colormap(k / 63.0);
    bmi.bmiHeader.biWidth = 1;
    bmi.bmiHeader.biHeight = 64;
    StretchDIBits(hdc, ml + pw + 12, mt, 14, ph, 0, 0, 1, 64,
                  bar, &bmi, DIB_RGB_COLORS, SRCCOPY);

    char buf[80];
    SetBkMode(hdc, TRANSPARENT);
    snprintf(buf, sizeof(buf), "%.4g", g_fmax);
    TextOutA(hdc, ml + pw + 28, mt - 4, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", g_fmin);
    TextOutA(hdc, ml + pw + 28, mt + ph - 10, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "u(x,y)  t = %.5g", g_cur_time);
    TextOutA(hdc, ml, py + 6, buf, (int)strlen(buf));
    TextOutA(hdc, ml - 14, mt + ph + 6, "x=0", 3);
    snprintf(buf, sizeof(buf), "x=%.3g", g_cfg.Lx);
    TextOutA(hdc, ml + pw - 30, mt + ph + 6, buf, (int)strlen(buf));
    TextOutA(hdc, px + 4, mt + ph - 10, "y=0", 3);
    snprintf(buf, sizeof(buf), "y=%.3g", g_cfg.Ly);
    TextOutA(hdc, px + 4, mt - 4, buf, (int)strlen(buf));
}

static void cb_paint(HDC hdc, int w, int h) {
    int px = PANEL_W + 10, py = 10;
    int panel_w = w - px - 10, panel_h = h - 20;
    if (panel_w < 120 || panel_h < 80) return;

    HPEN frame = CreatePen(PS_SOLID, 1, RGB(160, 160, 160));
    HPEN oldp = (HPEN)SelectObject(hdc, frame);
    SelectObject(hdc, GetStockObject(NULL_BRUSH));
    Rectangle(hdc, px, py, px + panel_w, py + panel_h);
    SelectObject(hdc, oldp);
    DeleteObject(frame);

    if (g_plot_mode == PLOT_2D) paint_2d(hdc, px, py, panel_w, panel_h);
    else if (g_plot_mode == PLOT_1D) paint_1d(hdc, px, py, panel_w, panel_h);
}

/* =============================================================================
 * 9. BUTTON CALLBACKS
 * ===========================================================================*/

typedef struct { const char *label; const char *insert; } PadKey;
static const PadKey PAD[] = {
    {"7","7"},{"8","8"},{"9","9"},{"+","+"},{"(","("},{")",")"},{"pi","pi"},{"e","e"},
    {"4","4"},{"5","5"},{"6","6"},{"-","-"},{"x","x"},{"y","y"},{"z","z"},{"t","t"},
    {"1","1"},{"2","2"},{"3","3"},{"*","*"},{"sin","sin("},{"cos","cos("},{"tan","tan("},{"^","^"},
    {"0","0"},{".","."},{",",","},{"/","/"},{"asin","asin("},{"acos","acos("},{"atan","atan("},{"sqrt","sqrt("},
    {"exp","exp("},{"ln","ln("},{"log","log("},{"abs","abs("},{"sinh","sinh("},{"cosh","cosh("},{"tanh","tanh("},{"x^2","^2"},
    {"mag","mag("},{"ang","ang("},{"atan2","atan2("},{"sign","sign("},{"pi/2","pi/2"},{"1/x","1/"},{"DEL",NULL},{"AC",NULL},
};
#define NPAD ((int)(sizeof(PAD) / sizeof(PAD[0])))

static void cb_pad(int key) {
    HWND target = g_expr_target ? g_expr_target : CTL(IDC_EDIT_U0);
    SetFocus(target);
    if (PAD[key].insert) {
        SendMessageA(target, EM_REPLACESEL, TRUE, (LPARAM)PAD[key].insert);
    } else if (!strcmp(PAD[key].label, "DEL")) {
        DWORD s = 0, e = 0;
        SendMessage(target, EM_GETSEL, (WPARAM)&s, (LPARAM)&e);
        if (s == e && s > 0) SendMessage(target, EM_SETSEL, s - 1, e);
        SendMessageA(target, EM_REPLACESEL, TRUE, (LPARAM)"");
    } else {
        SetWindowTextA(target, "");
    }
}

static void cb_stop(void) { g_stop_requested = 1; }

static void cb_clear(void) {
    if (g_running) return;
    g_plot_mode = PLOT_NONE;
    g_have_live = 0;
    g_held_count = 0;
    g_snap_count = 0;
    cb_status("plot cleared");
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* presets fill every box with a classic, ready-to-run problem              */
typedef struct {
    const char *name;
    const char *A, *B, *C, *D, *E, *F, *G;
    const char *S, *u0, *ut0, *bcL, *bcR, *bcB, *bcT;
    const char *Lx, *Ly, *nx, *ny, *dt, *Tend;
    int solver;
} Preset;
static const Preset PRESETS[] = {
    { "Laplace 2D:  uxx + uyy = 0 (hot top edge)",
      "0","0","1","1","0","0","0",
      "0", "0", "0", "0", "0", "0", "100*sin(pi*x)",
      "1","1","61","61","0.001","1", SV_SOR },
    { "Poisson 2D:  uxx + uyy = -100",
      "0","0","1","1","0","0","0",
      "100", "0", "0", "0", "0", "0", "0",
      "1","1","61","61","0.001","1", SV_SOR },
    { "Heat 1D:  ut = 0.025 uxx (sine initial)",
      "0","1","0.025","0","0","0","0",
      "0", "sin(pi*x)", "0", "0", "0", "0", "0",
      "1","1","51","1","0.002","10", SV_EXPLICIT },
    { "Heat 2D:  ut = 0.025 (uxx + uyy)",
      "0","1","0.025","0.025","0","0","0",
      "0", "sin(pi*x)*sin(pi*y)", "0", "0", "0", "0", "0",
      "1","1","51","51","0.002","10", SV_EXPLICIT },
    { "Wave 1D:  utt = uxx (plucked sine)",
      "1","0","1","0","0","0","0",
      "0", "sin(pi*x)", "0", "0", "0", "0", "0",
      "1","1","81","1","0.005","4", SV_EXPLICIT },
    { "Wave 2D:  utt = uxx + uyy (drum mode)",
      "1","0","1","1","0","0","0",
      "0", "sin(pi*x)*sin(pi*y)", "0", "0", "0", "0", "0",
      "1","1","61","61","0.005","3", SV_EXPLICIT },
    { "Damped wave 1D:  utt + 0.5 ut = uxx",
      "1","0.5","1","0","0","0","0",
      "0", "sin(pi*x)", "0", "0", "0", "0", "0",
      "1","1","81","1","0.005","8", SV_EXPLICIT },
};
#define NUM_PRESETS ((int)(sizeof(PRESETS) / sizeof(PRESETS[0])))

static void cb_preset(void) {
    int k = (int)SendMessage(CTL(IDC_COMBO_PRESET), CB_GETCURSEL, 0, 0);
    if (k < 0 || k >= NUM_PRESETS) return;
    const Preset *p = &PRESETS[k];
    SetWindowTextA(CTL(IDC_EDIT_CA), p->A);
    SetWindowTextA(CTL(IDC_EDIT_CB), p->B);
    SetWindowTextA(CTL(IDC_EDIT_CC), p->C);
    SetWindowTextA(CTL(IDC_EDIT_CD), p->D);
    SetWindowTextA(CTL(IDC_EDIT_CE), p->E);
    SetWindowTextA(CTL(IDC_EDIT_CF), p->F);
    SetWindowTextA(CTL(IDC_EDIT_CG), p->G);
    SetWindowTextA(CTL(IDC_EDIT_S),  p->S);
    SetWindowTextA(CTL(IDC_EDIT_U0), p->u0);
    SetWindowTextA(CTL(IDC_EDIT_UT0), p->ut0);
    SetWindowTextA(CTL(IDC_EDIT_BCL), p->bcL);
    SetWindowTextA(CTL(IDC_EDIT_BCR), p->bcR);
    SetWindowTextA(CTL(IDC_EDIT_BCB), p->bcB);
    SetWindowTextA(CTL(IDC_EDIT_BCT), p->bcT);
    SetWindowTextA(CTL(IDC_EDIT_LX), p->Lx);
    SetWindowTextA(CTL(IDC_EDIT_LY), p->Ly);
    SetWindowTextA(CTL(IDC_EDIT_NX), p->nx);
    SetWindowTextA(CTL(IDC_EDIT_NY), p->ny);
    SetWindowTextA(CTL(IDC_EDIT_DT), p->dt);
    SetWindowTextA(CTL(IDC_EDIT_TEND), p->Tend);
    SendMessage(CTL(IDC_COMBO_SOLVER), CB_SETCURSEL, p->solver, 0);
    cb_status("preset loaded: %s\r\npress RUN", p->name);
}

static void cb_run(void) {
    if (g_running) return;
    if (collect_config(&g_cfg) != 0) return;
    PdeConfig *c = &g_cfg;

    /* HOLD only makes sense for 1D curve results                            */
    if (!c->has_y
        && SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED
        && g_plot_mode == PLOT_1D)
        hold_live_run();
    else
        g_have_live = 0;
    g_snap_count = 0;

    g_running = 1;
    g_stop_requested = 0;
    EnableWindow(CTL(IDC_BTN_RUN), FALSE);
    EnableWindow(CTL(IDC_BTN_STOP), TRUE);

    /* classification + stability report shown while running                 */
    static char rep[4096];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "equation: %s, %s in space\r\n",
            !c->has_time ? "STATIC (elliptic)"
                         : (c->is_wave ? "HYPERBOLIC (wave-type)"
                                     : "PARABOLIC (diffusion-type)"),
            c->has_y ? "2D (x,y)" : "1D (x)");
    if (c->has_time && c->solver == SV_EXPLICIT) {
        if (c->is_wave) {
            double cfl = sqrt(fabs(c->C / c->A)) * c->dt / c->hx;
            sappend(rep, sizeof(rep),
                    "CFL number = %.3f (stable if <= 1)\r\n", cfl);
        } else {
            double r = fabs(c->C) * c->dt / (fabs(c->B) * c->hx * c->hx);
            if (c->has_y) r += fabs(c->D) * c->dt / (fabs(c->B) * c->hy * c->hy);
            sappend(rep, sizeof(rep),
                    "FTCS r = %.3f (stable if <= 0.5)\r\n", r);
        }
    }
    cb_status("%srunning...", rep);

    int rc = 0, sweeps = 0;
    double change = 0.0;
    if (!c->has_time) {
        sweeps = solve_static(c, g_ucurr, &change);
        publish_field(c, g_ucurr, 0.0);
        sappend(rep, sizeof(rep), "%s: %d sweeps, final max|du| = %.3g %s\r\n",
                SOLVER_NAMES[c->solver], sweeps, change,
                (change < c->tol) ? "(converged)" : "(NOT converged)");
    } else if (c->solver == SV_EXPLICIT) {
        rc = march_explicit(c);
        sappend(rep, sizeof(rep), "%s%s to t = %.5g\r\n",
                SOLVER_NAMES[c->solver],
                rc ? " STOPPED at" : " marched", g_cur_time);
    } else {
        rc = march_implicit_1d(c, (c->solver == SV_BE) ? 1.0 : 0.5);
        sappend(rep, sizeof(rep), "%s%s to t = %.5g\r\n",
                SOLVER_NAMES[c->solver],
                rc ? " STOPPED at" : " marched", g_cur_time);
    }
    if (!c->has_y && g_snap_count > 1) {
        sappend(rep, sizeof(rep), "plot curves are snapshots at t =");
        for (int s = 0; s < g_snap_count; s++)
            sappend(rep, sizeof(rep), " %.4g", g_snap_t[s]);
        sappend(rep, sizeof(rep), " (last curve = final)\r\n");
    }
    sappend(rep, sizeof(rep), "grid %d x %d, hx=%.4g%s",
            c->nx, c->ny, c->hx,
            c->has_y ? "" : " (1D)");
    cb_status("%s", rep);

    g_running = 0;
    if (!g_window_closed) {
        EnableWindow(CTL(IDC_BTN_RUN), TRUE);
        EnableWindow(CTL(IDC_BTN_STOP), FALSE);
        InvalidateRect(g_hwnd, NULL, FALSE);
    }
}

/* =============================================================================
 * 10. WINDOW PROCEDURE, CONTROL CREATION, MAIN
 * ===========================================================================*/

static LRESULT CALLBACK main_wnd_proc(HWND hwnd, UINT msg, WPARAM wp,
                                       LPARAM lp) {
    switch (msg) {
    case WM_COMMAND: {
        int id = LOWORD(wp), code = HIWORD(wp);
        /* the keypad follows the caret through every EXPRESSION box         */
        if (code == EN_SETFOCUS &&
            (id == IDC_EDIT_S || id == IDC_EDIT_U0 || id == IDC_EDIT_UT0 ||
             id == IDC_EDIT_BCL || id == IDC_EDIT_BCR ||
             id == IDC_EDIT_BCB || id == IDC_EDIT_BCT))
            g_expr_target = (HWND)lp;
        if (id >= IDC_PAD_BASE && id < IDC_PAD_BASE + NPAD && code == BN_CLICKED) {
            cb_pad(id - IDC_PAD_BASE);
            return 0;
        }
        switch (id) {
        case IDC_BTN_RUN:   cb_run();   return 0;
        case IDC_BTN_STOP:  cb_stop();  return 0;
        case IDC_BTN_CLEAR: cb_clear(); return 0;
        case IDC_COMBO_PRESET:
            if (code == CBN_SELCHANGE) cb_preset();
            return 0;
        }
        return 0;
    }
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC hdc = BeginPaint(hwnd, &ps);
        RECT rc;
        GetClientRect(hwnd, &rc);
        int w = rc.right - rc.left, h = rc.bottom - rc.top;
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
        g_stop_requested = 1;
        PostQuitMessage(0);
        return 0;
    }
    return DefWindowProc(hwnd, msg, wp, lp);
}

static HWND mk_ctl(const char *cls, const char *text, DWORD style,
                    int x, int y, int w, int h, int id) {
    HWND c = CreateWindowExA(0, cls, text, WS_CHILD | WS_VISIBLE | style,
                              x, y, w, h, g_hwnd, (HMENU)(INT_PTR)id,
                              GetModuleHandle(NULL), NULL);
    SendMessage(c, WM_SETFONT, (WPARAM)GetStockObject(DEFAULT_GUI_FONT), TRUE);
    if (id >= 200 && id < 232) g_ctl[id - 200] = c;
    return c;
}

static void create_controls(void) {
    int y = 8;
    const int lx = 10, lw = 74;
    const int ex = 90, ew = 396;
    const int rh = 25;

    mk_ctl("STATIC", "preset", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND cp = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                      ex, y, ew, 200, IDC_COMBO_PRESET);
    for (int i = 0; i < NUM_PRESETS; i++)
        SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)PRESETS[i].name);
    y += rh;

    mk_ctl("STATIC", "A utt + B ut = C uxx + D uyy + E ux + F uy + G u "
           "+ S(x,y,t)", SS_LEFT, lx, y + 2, PANEL_W - 20, 16, 0);
    y += 20;
    /* coefficient boxes: A B C D on one row, E F G on the next             */
    const struct { const char *lbl; int id; const char *def; } co1[] = {
        {"A", IDC_EDIT_CA, "0"}, {"B", IDC_EDIT_CB, "1"},
        {"C", IDC_EDIT_CC, "0.025"}, {"D", IDC_EDIT_CD, "0"},
    };
    for (int i = 0; i < 4; i++) {
        mk_ctl("STATIC", co1[i].lbl, SS_RIGHT, lx + i * 120, y + 4, 20, 18, 0);
        mk_ctl("EDIT", co1[i].def, WS_BORDER, lx + i * 120 + 26, y, 86, 22,
               co1[i].id);
    }
    y += rh;
    const struct { const char *lbl; int id; const char *def; } co2[] = {
        {"E", IDC_EDIT_CE, "0"}, {"F", IDC_EDIT_CF, "0"},
        {"G", IDC_EDIT_CG, "0"},
    };
    for (int i = 0; i < 3; i++) {
        mk_ctl("STATIC", co2[i].lbl, SS_RIGHT, lx + i * 120, y + 4, 20, 18, 0);
        mk_ctl("EDIT", co2[i].def, WS_BORDER, lx + i * 120 + 26, y, 86, 22,
               co2[i].id);
    }
    y += rh + 2;

    const struct { const char *lbl; int id; const char *def; } exprs[] = {
        { "S(x,y,t)",  IDC_EDIT_S,   "0" },
        { "u0(x,y)",   IDC_EDIT_U0,  "sin(pi*x)" },
        { "ut0(x,y)",  IDC_EDIT_UT0, "0" },
    };
    for (int i = 0; i < 3; i++) {
        mk_ctl("STATIC", exprs[i].lbl, SS_RIGHT, lx, y + 4, lw, 18, 0);
        mk_ctl("EDIT", exprs[i].def, WS_BORDER | ES_AUTOHSCROLL,
               ex, y, ew, 22, exprs[i].id);
        y += rh;
    }
    /* boundary conditions: two per row                                     */
    mk_ctl("STATIC", "BC x=0 / Lx", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0", WS_BORDER | ES_AUTOHSCROLL, ex, y, 190, 22, IDC_EDIT_BCL);
    mk_ctl("EDIT", "0", WS_BORDER | ES_AUTOHSCROLL, ex + 206, y, 190, 22, IDC_EDIT_BCR);
    y += rh;
    mk_ctl("STATIC", "BC y=0 / Ly", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0", WS_BORDER | ES_AUTOHSCROLL, ex, y, 190, 22, IDC_EDIT_BCB);
    mk_ctl("EDIT", "0", WS_BORDER | ES_AUTOHSCROLL, ex + 206, y, 190, 22, IDC_EDIT_BCT);
    y += rh + 2;

    mk_ctl("STATIC", "Lx Ly Nx Ny", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1",  WS_BORDER, ex, y, 90, 22, IDC_EDIT_LX);
    mk_ctl("EDIT", "1",  WS_BORDER, ex + 100, y, 90, 22, IDC_EDIT_LY);
    mk_ctl("EDIT", "51", WS_BORDER, ex + 200, y, 90, 22, IDC_EDIT_NX);
    mk_ctl("EDIT", "1",  WS_BORDER, ex + 300, y, 90, 22, IDC_EDIT_NY);
    y += rh;
    mk_ctl("STATIC", "dt   Tend", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0.002", WS_BORDER, ex, y, 90, 22, IDC_EDIT_DT);
    mk_ctl("EDIT", "10",    WS_BORDER, ex + 100, y, 90, 22, IDC_EDIT_TEND);
    y += rh + 2;

    mk_ctl("STATIC", "solver", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND cs = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                      ex, y, ew, 160, IDC_COMBO_SOLVER);
    for (int i = 0; i < NUM_SOLVERS; i++)
        SendMessageA(cs, CB_ADDSTRING, 0, (LPARAM)SOLVER_NAMES[i]);
    SendMessage(cs, CB_SETCURSEL, 0, 0);
    y += rh;
    mk_ctl("STATIC", "tol iter om", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1e-6", WS_BORDER, ex, y, 90, 22, IDC_EDIT_TOL);
    mk_ctl("EDIT", "5000", WS_BORDER, ex + 100, y, 90, 22, IDC_EDIT_MAXIT);
    mk_ctl("EDIT", "1.8",  WS_BORDER, ex + 200, y, 90, 22, IDC_EDIT_OMEGA);
    y += rh + 2;

    mk_ctl("BUTTON", "Hold previous 1D result", BS_AUTOCHECKBOX,
           lx, y + 4, 170, 22, IDC_CHECK_HOLD);
    mk_ctl("BUTTON", "RUN",   BS_PUSHBUTTON, ex + 100, y, 84, 28, IDC_BTN_RUN);
    mk_ctl("BUTTON", "STOP",  BS_PUSHBUTTON, ex + 194, y, 84, 28, IDC_BTN_STOP);
    mk_ctl("BUTTON", "CLEAR", BS_PUSHBUTTON, ex + 288, y, 84, 28, IDC_BTN_CLEAR);
    EnableWindow(CTL(IDC_BTN_STOP), FALSE);
    y += 34;

    mk_ctl("STATIC", "keypad - types into S / u0 / ut0 / BC boxes:",
           SS_LEFT, lx, y, 320, 16, 0);
    y += 17;
    for (int i = 0; i < NPAD; i++) {
        int col = i % 8, row = i / 8;
        mk_ctl("BUTTON", PAD[i].label, BS_PUSHBUTTON,
               lx + col * 60, y + row * 26, 56, 23, IDC_PAD_BASE + i);
    }
    y += (NPAD / 8) * 26 + 6;

    mk_ctl("EDIT", "pick a preset (or set coefficients), choose a solver, "
           "press RUN",
           WS_BORDER | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL | WS_VSCROLL,
           lx, y, PANEL_W - 25, 150, IDC_STATUS);
}

int main(void) {
    WNDCLASSA wc = {0};
    wc.lpfnWndProc = main_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "PdeGuiMainWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName,
                              "PDE Lab - Finite Difference Method "
                              "(Laplace / Poisson / Heat / Wave / general)",
                              WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                              CW_USEDEFAULT, CW_USEDEFAULT, 1280, 860,
                              NULL, NULL, wc.hInstance, NULL);
    create_controls();
    ShowWindow(g_hwnd, SW_SHOW);
    UpdateWindow(g_hwnd);

    MSG msg;
    while (GetMessage(&msg, NULL, 0, 0)) {
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }
    return 0;
}
