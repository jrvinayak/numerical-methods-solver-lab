/* =============================================================================
 * diffint_gui.c
 *
 * GUI lab for NUMERICAL DIFFERENTIATION AND INTEGRATION.
 *
 * Two problem families (problem drop-down), each with its own solvers:
 *
 *   1. DIFFERENTIATION of TABULATED DATA (methods of finite differences)
 *      The data is a two-column table "x, y" - one point per line, exactly
 *      like a time-series (first column abscissa/time, second the value).
 *      Solvers:
 *        - Derivatives from Newton's FORWARD  difference polynomial (even h)
 *        - Derivatives from Newton's BACKWARD difference polynomial (even h)
 *        - Derivatives from the DIVIDED difference polynomial     (uneven)
 *      The app reports dy/dx and d2y/dx2 at the requested x* and plots the
 *      whole derivative curve P'(x) obtained by differentiating the
 *      interpolating polynomial.
 *
 *   2. INTEGRATION of a function f(x) over [a, b]
 *      f(x) is typed with the CALCULATOR KEYPAD (digits, arithmetic,
 *      variables x y z t, trig / inverse trig / hyperbolic, exp ln log,
 *      sqrt, abs, magnitude mag(a,b), angle ang(a,b), sign, pi, e).
 *      Uniform mesh solvers:
 *        - Trapezoidal rule
 *        - Simpson's 1/3 rule       (n must be even)
 *        - Simpson's 3/8 rule       (n must be a multiple of 3)
 *        - Romberg method           (Richardson-extrapolated trapezoids)
 *      Non-uniform spacing solver:
 *        - Gauss-Legendre quadrature (optimal nodes = Legendre roots)
 *      The plot shows f(x) with the actual sample nodes marked, so the
 *      difference between uniform meshes and Gauss nodes is visible.
 *
 * SOLVER SETTINGS: n subintervals, Romberg tolerance + max levels,
 * Gauss-Legendre point count. HOLD overlays previous results; CLEAR wipes.
 *
 * PROGRAM STRUCTURE - identical scheme to the sibling apps: main() builds
 * the window; the window procedure dispatches WM_COMMAND / WM_PAINT to
 * callbacks; each numerical method is a standalone C function.
 *
 * FILE LAYOUT
 *   1. Constants, control IDs, globals
 *   2. Expression engine (compile once -> stack-machine evaluation)
 *   3. Plot model (curves, live + held)
 *   4. Differentiation methods (finite differences)
 *   5. Integration methods
 *   6. Input parsing (table, numbers)
 *   7. Output callbacks (paint, status)
 *   8. Button callbacks (compute, clear, keypad)
 *   9. Window procedure + control creation + main
 *
 * Build:  gcc -std=c99 diffint_gui.c -o diffint_gui.exe -lgdi32 -luser32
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

#define PANEL_W   500
#define MAX_LINE  8192
#define MAX_DATA  50              /* max table points                        */
#define MAX_ROMB  20              /* max Romberg levels (2^19 intervals!)    */
#define MAX_GL    64              /* max Gauss-Legendre points               */

#define MAX_PTS     600
#define MAX_CURVES  4
#define MAX_HELD    6

#define IDC_COMBO_PROBLEM 201
#define IDC_COMBO_SOLVER  202
#define IDC_EDIT_TABLE    203
#define IDC_EDIT_XSTAR    204
#define IDC_EDIT_FX       205
#define IDC_EDIT_A        206
#define IDC_EDIT_B        207
#define IDC_EDIT_N        208     /* subintervals for the uniform rules      */
#define IDC_EDIT_TOL      209     /* Romberg stopping tolerance              */
#define IDC_EDIT_LEV      210     /* Romberg max levels                      */
#define IDC_EDIT_GLN      211     /* Gauss-Legendre point count              */
#define IDC_CHECK_HOLD    212
#define IDC_BTN_RUN       213
#define IDC_BTN_CLEAR     214
#define IDC_STATUS        215

#define IDC_PAD_BASE      700

static HWND g_hwnd = NULL;
static HWND g_ctl[32];
#define CTL(id) g_ctl[(id) - 200]
static HWND g_expr_target = NULL;

enum { PROB_DIFF = 0, PROB_INT = 1 };
enum { DM_FORWARD = 0, DM_BACKWARD = 1, DM_DIVDIFF = 2 };
enum { IM_TRAP = 0, IM_SIMP13 = 1, IM_SIMP38 = 2, IM_ROMBERG = 3, IM_GAUSS = 4 };

static const char *SOLVERS_DIFF[] = {
    "Derivative via Newton FORWARD differences (even h)",
    "Derivative via Newton BACKWARD differences (even h)",
    "Derivative via DIVIDED differences (uneven x)",
};
static const char *SOLVERS_INT[] = {
    "Uniform | Trapezoidal rule",
    "Uniform | Simpson's 1/3 rule (n even)",
    "Uniform | Simpson's 3/8 rule (n mult. of 3)",
    "Uniform | Romberg method (extrapolation)",
    "Non-uniform | Gauss-Legendre quadrature",
};

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150), RGB(0, 150, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

static int finite_d(double v) {
    return (v == v) && (v < 1e308) && (v > -1e308);
}

/* =============================================================================
 * 2. EXPRESSION ENGINE - same design as eq_gui.c / interp_gui.c: recursive
 * descent compiles the text once to postfix opcodes; a stack machine
 * evaluates them (fast enough for Romberg's thousands of samples).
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
 * 3. PLOT MODEL - curves (polyline or markers), live + held runs.
 * ===========================================================================*/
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

/* =============================================================================
 * 4. DIFFERENTIATION METHODS - finite differences on tabulated data.
 *
 * All three solvers share one idea: fit the interpolating POLYNOMIAL to
 * the table (in forward-difference, backward-difference or divided-
 * difference form) and differentiate that polynomial ANALYTICALLY. The
 * only piece of machinery needed is the derivative of a product
 *      p(v) = (v - a_0)(v - a_1)...(v - a_{k-1})
 * which by the product rule is a sum over "leave one factor out" terms,
 * and its second derivative a sum over "leave two out":
 * ===========================================================================*/

/* value, first and second derivative of  prod_{j<k} (v - a[j])  at v.
 * O(k^2)/O(k^3) - trivial for k <= MAX_DATA.                                */
static void prod_derivs(const double *a, int k, double v,
                         double *p, double *dp, double *ddp) {
    *p = 1.0;
    for (int j = 0; j < k; j++) *p *= (v - a[j]);

    *dp = 0.0;                                    /* sum_i prod_{j!=i}      */
    for (int i = 0; i < k; i++) {
        double m = 1.0;
        for (int j = 0; j < k; j++)
            if (j != i) m *= (v - a[j]);
        *dp += m;
    }
    *ddp = 0.0;                                   /* sum_{i!=l} prod_{j!=i,l}*/
    for (int i = 0; i < k; i++)
        for (int l = 0; l < k; l++) {
            if (l == i) continue;
            double m = 1.0;
            for (int j = 0; j < k; j++)
                if (j != i && j != l) m *= (v - a[j]);
            *ddp += m;
        }
}

/* forward-difference table ft[k][i] = D^k y_i (also serves backward reads) */
static void fdiff_build(const double *ys, int n,
                         double ft[MAX_DATA][MAX_DATA]) {
    for (int i = 0; i < n; i++) ft[0][i] = ys[i];
    for (int k = 1; k < n; k++)
        for (int i = 0; i + k < n; i++)
            ft[k][i] = ft[k-1][i+1] - ft[k-1][i];
}

/* DERIVATIVES FROM NEWTON'S FORWARD DIFFERENCE POLYNOMIAL
 * With s = (x - x0)/h the polynomial is
 *      P(x) = sum_k  D^k y0 / k! * s(s-1)...(s-k+1)
 * Chain rule (ds/dx = 1/h):
 *      P'(x)  = (1/h)   sum_k D^k y0/k! * d/ds  [s(s-1)..]
 *      P''(x) = (1/h^2) sum_k D^k y0/k! * d2/ds2[s(s-1)..]
 * At x = x0 (s=0) this reduces to the textbook series
 *      y' = (1/h)(Dy0 - D2y0/2 + D3y0/3 - ...)                              */
static void deriv_forward(const double *xs, double h,
                           double ft[MAX_DATA][MAX_DATA], int n, double x,
                           double *d1, double *d2) {
    double s = (x - xs[0]) / h;
    double roots[MAX_DATA];                       /* a_j = j : s(s-1)(s-2).. */
    double fact = 1.0;
    *d1 = 0.0;
    *d2 = 0.0;
    for (int k = 1; k < n; k++) {
        roots[k - 1] = k - 1;
        fact *= k;
        double p, dp, ddp;
        prod_derivs(roots, k, s, &p, &dp, &ddp);
        *d1 += ft[k][0] / fact * dp;
        *d2 += ft[k][0] / fact * ddp;
    }
    *d1 /= h;
    *d2 /= h * h;
}

/* DERIVATIVES FROM NEWTON'S BACKWARD DIFFERENCE POLYNOMIAL
 * With s = (x - x_n)/h and grad^k y_n = ft[k][n-1-k]:
 *      P(x) = sum_k grad^k y_n / k! * s(s+1)...(s+k-1)                      */
static void deriv_backward(const double *xs, double h,
                            double ft[MAX_DATA][MAX_DATA], int n, double x,
                            double *d1, double *d2) {
    double s = (x - xs[n - 1]) / h;
    double roots[MAX_DATA];                       /* a_j = -j                */
    double fact = 1.0;
    *d1 = 0.0;
    *d2 = 0.0;
    for (int k = 1; k < n; k++) {
        roots[k - 1] = -(k - 1);
        fact *= k;
        double p, dp, ddp;
        prod_derivs(roots, k, s, &p, &dp, &ddp);
        *d1 += ft[k][n - 1 - k] / fact * dp;
        *d2 += ft[k][n - 1 - k] / fact * ddp;
    }
    *d1 /= h;
    *d2 /= h * h;
}

/* DERIVATIVES FROM THE DIVIDED DIFFERENCE POLYNOMIAL (uneven x allowed)
 *      P(x) = c0 + c1 (x-x0) + c2 (x-x0)(x-x1) + ...
 * where c_k = f[x0..xk]. Differentiate term by term with prod_derivs
 * directly in x (the "roots" are the data abscissae themselves).           */
static void divdiff_build(const double *xs, const double *ys, int n,
                           double dd[MAX_DATA][MAX_DATA], double *coef) {
    for (int i = 0; i < n; i++) dd[0][i] = ys[i];
    for (int k = 1; k < n; k++)
        for (int i = 0; i + k < n; i++)
            dd[k][i] = (dd[k-1][i+1] - dd[k-1][i]) / (xs[i+k] - xs[i]);
    for (int k = 0; k < n; k++) coef[k] = dd[k][0];
}

static void deriv_divdiff(const double *xs, const double *coef, int n,
                           double x, double *d1, double *d2) {
    *d1 = 0.0;
    *d2 = 0.0;
    for (int k = 1; k < n; k++) {
        double p, dp, ddp;
        prod_derivs(xs, k, x, &p, &dp, &ddp);     /* d/dx prod (x - x_j)    */
        *d1 += coef[k] * dp;
        *d2 += coef[k] * ddp;
    }
}

/* =============================================================================
 * 5. INTEGRATION METHODS -  I = integral of f over [a, b]
 * ===========================================================================*/

/* TRAPEZOIDAL RULE (uniform mesh, n subintervals, error O(h^2))
 * Approximates f by a straight line on each strip:
 *      I = h * ( f0/2 + f1 + ... + f_{n-1} + fn/2 )                         */
static double integ_trapezoid(const Expr *f, double a, double b, int n) {
    double h = (b - a) / n;
    double s = 0.5 * (expr_eval(f, a, 0, 0, 0) + expr_eval(f, b, 0, 0, 0));
    for (int i = 1; i < n; i++)
        s += expr_eval(f, a + i * h, 0, 0, 0);
    return h * s;
}

/* SIMPSON'S 1/3 RULE (uniform, n EVEN, error O(h^4))
 * A parabola through each pair of strips:
 *      I = h/3 * ( f0 + 4 f1 + 2 f2 + 4 f3 + ... + 4 f_{n-1} + fn )         */
static double integ_simpson13(const Expr *f, double a, double b, int n) {
    double h = (b - a) / n;
    double s = expr_eval(f, a, 0, 0, 0) + expr_eval(f, b, 0, 0, 0);
    for (int i = 1; i < n; i++)
        s += (i % 2 ? 4.0 : 2.0) * expr_eval(f, a + i * h, 0, 0, 0);
    return h / 3.0 * s;
}

/* SIMPSON'S 3/8 RULE (uniform, n MULTIPLE OF 3, error O(h^4))
 * A cubic through each triple of strips:
 *      I = 3h/8 * ( f0 + 3 f1 + 3 f2 + 2 f3 + 3 f4 + ... + fn )             */
static double integ_simpson38(const Expr *f, double a, double b, int n) {
    double h = (b - a) / n;
    double s = expr_eval(f, a, 0, 0, 0) + expr_eval(f, b, 0, 0, 0);
    for (int i = 1; i < n; i++)
        s += (i % 3 ? 3.0 : 2.0) * expr_eval(f, a + i * h, 0, 0, 0);
    return 3.0 * h / 8.0 * s;
}

/* ROMBERG METHOD (uniform base mesh + Richardson extrapolation)
 * Column 0: trapezoid results with 1, 2, 4, 8, ... intervals; each level
 * REUSES the previous sum and only adds the NEW midpoints:
 *      T(h/2) = T(h)/2 + (h/2) * sum of f at the new points
 * Extrapolation kills the h^2, h^4, ... error terms one by one:
 *      R[k][j] = ( 4^j R[k][j-1] - R[k-1][j-1] ) / ( 4^j - 1 )
 * The diagonal converges extremely fast for smooth f. Stops when two
 * successive diagonal entries agree to 'tol'. Returns the level count.     */
static int integ_romberg(const Expr *f, double a, double b, double tol,
                          int max_lev, double R[MAX_ROMB][MAX_ROMB],
                          double *result) {
    double h = b - a;
    R[0][0] = 0.5 * h * (expr_eval(f, a, 0, 0, 0) + expr_eval(f, b, 0, 0, 0));
    int k;
    for (k = 1; k < max_lev; k++) {
        h *= 0.5;
        long pts = 1L << (k - 1);                 /* new midpoints count    */
        double s = 0.0;
        for (long i = 0; i < pts; i++)
            s += expr_eval(f, a + (2 * i + 1) * h, 0, 0, 0);
        R[k][0] = 0.5 * R[k-1][0] + h * s;        /* refined trapezoid      */

        double p4 = 4.0;
        for (int j = 1; j <= k; j++) {            /* extrapolate the row    */
            R[k][j] = (p4 * R[k][j-1] - R[k-1][j-1]) / (p4 - 1.0);
            p4 *= 4.0;
        }
        if (fabs(R[k][k] - R[k-1][k-1]) < tol) {
            *result = R[k][k];
            return k + 1;
        }
    }
    *result = R[max_lev-1][max_lev-1];
    return max_lev;
}

/* GAUSS-LEGENDRE QUADRATURE (optimal NON-UNIFORM nodes)
 * An n-point rule integrates polynomials up to degree 2n-1 EXACTLY - the
 * best possible - by choosing the nodes as the roots of the Legendre
 * polynomial P_n on [-1,1] and weights w_i = 2 / ((1-x_i^2) P_n'(x_i)^2).
 *
 * The roots are found with Newton's method starting from the excellent
 * Chebyshev-like guess cos(pi (i - 1/4)/(n + 1/2)); P_n and P_n' come from
 * the three-term recurrence
 *      (k+1) P_{k+1}(x) = (2k+1) x P_k(x) - k P_{k-1}(x)
 *      P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1)
 * Finally [a,b] is mapped onto [-1,1]:  x = (a+b)/2 + (b-a)/2 * xi.         */
static void gauss_legendre_nodes(int n, double *xi, double *wi) {
    for (int i = 0; i < n; i++) {
        double x = cos(3.14159265358979323846 * (i + 0.75) / (n + 0.5));
        double pn = 0, dpn = 0;
        for (int it = 0; it < 100; it++) {        /* Newton on P_n(x) = 0   */
            double p0 = 1.0, p1 = x;              /* P_0, P_1               */
            for (int k = 1; k < n; k++) {         /* recurrence up to P_n   */
                double p2 = ((2.0*k + 1.0) * x * p1 - k * p0) / (k + 1.0);
                p0 = p1;
                p1 = p2;
            }
            pn = p1;                              /* P_n(x)                 */
            dpn = n * (x * p1 - p0) / (x * x - 1.0);
            double dx = pn / dpn;
            x -= dx;
            if (fabs(dx) < 1e-15) break;
        }
        xi[i] = x;
        wi[i] = 2.0 / ((1.0 - x * x) * dpn * dpn);
    }
}

static double integ_gauss(const Expr *f, double a, double b, int n,
                           double *nodes_out) {
    double xi[MAX_GL], wi[MAX_GL];
    gauss_legendre_nodes(n, xi, wi);
    double c = 0.5 * (a + b), m = 0.5 * (b - a);
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        double x = c + m * xi[i];                 /* map [-1,1] -> [a,b]    */
        if (nodes_out) nodes_out[i] = x;
        s += wi[i] * expr_eval(f, x, 0, 0, 0);
    }
    return m * s;                                 /* dx = m dxi             */
}

/* =============================================================================
 * 6. INPUT PARSING
 * ===========================================================================*/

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

/* two-column "x, y" table, one point per line; sorted; duplicates rejected  */
static int parse_table(double *xs, double *ys, int *n_out, char *err,
                        int errsize) {
    static char text[MAX_LINE];
    get_edit(IDC_EDIT_TABLE, text, sizeof(text));
    int n = 0;
    char *line = text;
    while (line && *line) {
        char *nl = strpbrk(line, "\r\n");
        if (nl) *nl = '\0';
        char *ptr = line;
        while (*ptr == ' ' || *ptr == '\t') ptr++;
        if (*ptr) {
            char *end;
            double vx = strtod(ptr, &end);
            if (end == ptr) { snprintf(err, errsize, "bad x in line '%s'", line); return -1; }
            ptr = end;
            while (*ptr == ' ' || *ptr == '\t' || *ptr == ',') ptr++;
            double vy = strtod(ptr, &end);
            if (end == ptr) { snprintf(err, errsize, "missing y in line '%s'", line); return -1; }
            if (n >= MAX_DATA) { snprintf(err, errsize, "too many points (max %d)", MAX_DATA); return -1; }
            xs[n] = vx;
            ys[n] = vy;
            n++;
        }
        if (!nl) break;
        line = nl + 1;
        while (*line == '\r' || *line == '\n') line++;
    }
    if (n < 2) { snprintf(err, errsize, "need at least 2 data points"); return -1; }
    for (int i = 1; i < n; i++) {
        double kx = xs[i], ky = ys[i];
        int j = i - 1;
        while (j >= 0 && xs[j] > kx) { xs[j+1] = xs[j]; ys[j+1] = ys[j]; j--; }
        xs[j+1] = kx; ys[j+1] = ky;
    }
    for (int i = 1; i < n; i++)
        if (xs[i] - xs[i-1] < 1e-12) {
            snprintf(err, errsize, "duplicate x value %.6g", xs[i]);
            return -1;
        }
    *n_out = n;
    return 0;
}

/* =============================================================================
 * 7. OUTPUT CALLBACKS - status + paint (same generic plot as sibling apps)
 * ===========================================================================*/

static void cb_status(const char *fmt, ...) {
    char buf[8192];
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
        HBRUSH br = CreateSolidBrush(col);
        HBRUSH oldb = (HBRUSH)SelectObject(hdc, br);
        int started = 0;
        for (int i = 0; i < c->n; i++) {
            if (!finite_d(c->x[i]) || !finite_d(c->y[i])) { started = 0; continue; }
            int px = ml + (int)((c->x[i] - x0) / (x1 - x0) * pw);
            int py = mt + (int)((y1 - c->y[i]) / (y1 - y0) * ph);
            if (c->marker) {
                Ellipse(hdc, px - 3, py - 3, px + 4, py + 4);
            } else {
                if (!started) { MoveToEx(hdc, px, py, NULL); started = 1; }
                else LineTo(hdc, px, py);
            }
        }
        SelectObject(hdc, oldb);
        DeleteObject(br);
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
    if (x0 < 0 && x1 > 0) {
        int zx = ml + (int)((0.0 - x0) / (x1 - x0) * pw);
        MoveToEx(hdc, zx, mt, NULL);
        LineTo(hdc, zx, mt + ph);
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

/* =============================================================================
 * 8. BUTTON CALLBACKS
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
    HWND target = g_expr_target ? g_expr_target : CTL(IDC_EDIT_FX);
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

static void cb_clear(void) {
    g_have_live = 0;
    g_held_count = 0;
    cb_status("plot cleared");
    InvalidateRect(g_hwnd, NULL, FALSE);
}

static void cb_problem_changed(void) {
    int problem = (int)SendMessage(CTL(IDC_COMBO_PROBLEM), CB_GETCURSEL, 0, 0);
    HWND combo = CTL(IDC_COMBO_SOLVER);
    SendMessage(combo, CB_RESETCONTENT, 0, 0);
    const char **names = (problem == PROB_INT) ? SOLVERS_INT : SOLVERS_DIFF;
    int count = (problem == PROB_INT) ? 5 : 3;
    for (int i = 0; i < count; i++)
        SendMessageA(combo, CB_ADDSTRING, 0, (LPARAM)names[i]);
    SendMessage(combo, CB_SETCURSEL, 0, 0);

    EnableWindow(CTL(IDC_EDIT_TABLE), problem == PROB_DIFF);
    EnableWindow(CTL(IDC_EDIT_XSTAR), problem == PROB_DIFF);
    EnableWindow(CTL(IDC_EDIT_FX),  problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_A),   problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_B),   problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_N),   problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_TOL), problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_LEV), problem == PROB_INT);
    EnableWindow(CTL(IDC_EDIT_GLN), problem == PROB_INT);
}

/* ---- COMPUTE for the differentiation family ----------------------------- */
static void run_differentiation(int method) {
    char err[256];
    double xs[MAX_DATA], ys[MAX_DATA];
    int n;
    if (parse_table(xs, ys, &n, err, sizeof(err)) != 0) {
        cb_status("table error: %s", err);
        return;
    }
    double xstar;
    if (get_edit_double(IDC_EDIT_XSTAR, &xstar) != 0) {
        cb_status("error: x* must be a number");
        return;
    }

    static double tab[MAX_DATA][MAX_DATA];
    double coef[MAX_DATA];
    double h = xs[1] - xs[0];

    if (method == DM_FORWARD || method == DM_BACKWARD) {
        for (int i = 1; i < n - 1; i++)          /* uniform mesh required   */
            if (fabs((xs[i+1] - xs[i]) - h) > 1e-9 * (1.0 + fabs(h))) {
                cb_status("error: x spacing not uniform - use the divided "
                          "difference solver for uneven data");
                return;
            }
        fdiff_build(ys, n, tab);
    } else {
        divdiff_build(xs, ys, n, tab, coef);
    }

    double d1, d2;
    switch (method) {
    case DM_FORWARD:  deriv_forward(xs, h, tab, n, xstar, &d1, &d2); break;
    case DM_BACKWARD: deriv_backward(xs, h, tab, n, xstar, &d1, &d2); break;
    default:          deriv_divdiff(xs, coef, n, xstar, &d1, &d2); break;
    }

    /* plot: data points + derivative curve P'(x) + the queried point       */
    if (SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED)
        hold_live_run();
    else
        g_have_live = 0;
    memset(&g_live, 0, sizeof(g_live));
    snprintf(g_live.xlabel, sizeof(g_live.xlabel), "x");
    snprintf(g_live.ylabel, sizeof(g_live.ylabel), "data y + derivative P'(x)");
    curve_add(&g_live, 0);
    for (int i = 0; i < MAX_PTS - 1; i++) {
        double x = xs[0] + (xs[n-1] - xs[0]) * i / (MAX_PTS - 2);
        double e1, e2;
        switch (method) {
        case DM_FORWARD:  deriv_forward(xs, h, tab, n, x, &e1, &e2); break;
        case DM_BACKWARD: deriv_backward(xs, h, tab, n, x, &e1, &e2); break;
        default:          deriv_divdiff(xs, coef, n, x, &e1, &e2); break;
        }
        curve_push(&g_live, x, e1);
    }
    curve_add(&g_live, 1);
    for (int i = 0; i < n; i++) curve_push(&g_live, xs[i], ys[i]);
    curve_add(&g_live, 1);
    curve_push(&g_live, xstar, d1);
    g_have_live = 1;

    static char rep[8192];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "%s\r\nn = %d points\r\n\r\n"
            "dy/dx   at x* = %.10g :  %.12g\r\n"
            "d2y/dx2 at x* = %.10g :  %.12g\r\n\r\n",
            SOLVERS_DIFF[method], n, xstar, d1, xstar, d2);
    if (method == DM_DIVDIFF) {
        sappend(rep, sizeof(rep), "divided difference coefficients:\r\n");
        for (int k = 0; k < n && k < 10; k++)
            sappend(rep, sizeof(rep), "  f[x0..x%d] = %.10g\r\n", k, coef[k]);
    } else {
        sappend(rep, sizeof(rep), "h = %.10g, difference table:\r\n", h);
        for (int i = 0; i < n && i < 10; i++) {
            sappend(rep, sizeof(rep), "%9.4g |", ys[i]);
            for (int k = 1; k < n - i && k <= 6; k++)
                sappend(rep, sizeof(rep), " %9.4g", tab[k][i]);
            sappend(rep, sizeof(rep), "\r\n");
        }
    }
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* ---- COMPUTE for the integration family --------------------------------- */
static void run_integration(int method) {
    char text[MAX_LINE], err[256];
    Expr f;
    get_edit(IDC_EDIT_FX, text, sizeof(text));
    if (expr_compile(text, &f, err, sizeof(err)) != 0) {
        cb_status("f(x) error: %s", err);
        return;
    }
    double a, b;
    if (get_edit_double(IDC_EDIT_A, &a) != 0
        || get_edit_double(IDC_EDIT_B, &b) != 0 || a >= b) {
        cb_status("error: limits need a < b");
        return;
    }
    int n;
    if (get_edit_int(IDC_EDIT_N, &n) != 0 || n < 1 || n > 100000) n = 10;

    double result = 0.0;
    double glnodes[MAX_GL];
    int gln = 0, romb_levels = 0;
    static double R[MAX_ROMB][MAX_ROMB];

    switch (method) {
    case IM_TRAP:
        result = integ_trapezoid(&f, a, b, n);
        break;
    case IM_SIMP13:
        if (n % 2) { cb_status("error: Simpson 1/3 needs an EVEN n (n=%d)", n); return; }
        result = integ_simpson13(&f, a, b, n);
        break;
    case IM_SIMP38:
        if (n % 3) { cb_status("error: Simpson 3/8 needs n divisible by 3 (n=%d)", n); return; }
        result = integ_simpson38(&f, a, b, n);
        break;
    case IM_ROMBERG: {
        double tol;
        int lev;
        if (get_edit_double(IDC_EDIT_TOL, &tol) != 0 || tol <= 0) tol = 1e-10;
        if (get_edit_int(IDC_EDIT_LEV, &lev) != 0 || lev < 2) lev = 12;
        if (lev > MAX_ROMB) lev = MAX_ROMB;
        romb_levels = integ_romberg(&f, a, b, tol, lev, R, &result);
        break;
    }
    default:
        if (get_edit_int(IDC_EDIT_GLN, &gln) != 0 || gln < 1) gln = 5;
        if (gln > MAX_GL) gln = MAX_GL;
        result = integ_gauss(&f, a, b, gln, glnodes);
        break;
    }

    /* plot: f(x) + the sample nodes actually used by the rule              */
    if (SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED)
        hold_live_run();
    else
        g_have_live = 0;
    memset(&g_live, 0, sizeof(g_live));
    snprintf(g_live.xlabel, sizeof(g_live.xlabel), "x");
    snprintf(g_live.ylabel, sizeof(g_live.ylabel), "f(x) + quadrature nodes");
    curve_add(&g_live, 0);
    for (int i = 0; i < MAX_PTS - 1; i++) {
        double x = a + (b - a) * i / (MAX_PTS - 2);
        curve_push(&g_live, x, expr_eval(&f, x, 0, 0, 0));
    }
    curve_add(&g_live, 1);
    if (method == IM_GAUSS) {
        for (int i = 0; i < gln; i++)
            curve_push(&g_live, glnodes[i],
                       expr_eval(&f, glnodes[i], 0, 0, 0));
    } else {
        int show_n = (method == IM_ROMBERG)
                     ? (1 << ((romb_levels < 7 ? romb_levels : 7) - 1)) : n;
        for (int i = 0; i <= show_n && i < MAX_PTS; i++) {
            double x = a + (b - a) * i / show_n;
            curve_push(&g_live, x, expr_eval(&f, x, 0, 0, 0));
        }
    }
    g_have_live = 1;

    static char rep[8192];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "%s\r\n[a, b] = [%.6g, %.6g]\r\n\r\n"
            "INTEGRAL = %.14g\r\n\r\n", SOLVERS_INT[method], a, b, result);
    if (method == IM_ROMBERG) {
        sappend(rep, sizeof(rep), "Romberg table (diagonal converges):\r\n");
        for (int k = 0; k < romb_levels && k < 8; k++) {
            for (int j = 0; j <= k && j < 6; j++)
                sappend(rep, sizeof(rep), " %14.10g", R[k][j]);
            sappend(rep, sizeof(rep), "\r\n");
        }
        sappend(rep, sizeof(rep), "levels used: %d\r\n", romb_levels);
    } else if (method == IM_GAUSS) {
        sappend(rep, sizeof(rep), "%d Gauss-Legendre nodes (non-uniform, "
                "clustered near the ends):\r\n", gln);
        for (int i = 0; i < gln && i < 16; i++)
            sappend(rep, sizeof(rep), "  x%-2d = %.10g\r\n", i + 1, glnodes[i]);
    } else {
        sappend(rep, sizeof(rep), "n = %d uniform subintervals, h = %.10g\r\n",
                n, (b - a) / n);
    }
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

static void cb_run(void) {
    int problem = (int)SendMessage(CTL(IDC_COMBO_PROBLEM), CB_GETCURSEL, 0, 0);
    int method  = (int)SendMessage(CTL(IDC_COMBO_SOLVER), CB_GETCURSEL, 0, 0);
    if (method < 0) { cb_status("error: pick a solver"); return; }
    if (problem == PROB_INT) run_integration(method);
    else run_differentiation(method);
}

/* =============================================================================
 * 9. WINDOW PROCEDURE, CONTROL CREATION, MAIN
 * ===========================================================================*/

static LRESULT CALLBACK main_wnd_proc(HWND hwnd, UINT msg, WPARAM wp,
                                       LPARAM lp) {
    switch (msg) {
    case WM_COMMAND: {
        int id = LOWORD(wp), code = HIWORD(wp);
        if (code == EN_SETFOCUS && id == IDC_EDIT_FX)
            g_expr_target = (HWND)lp;
        if (id >= IDC_PAD_BASE && id < IDC_PAD_BASE + NPAD && code == BN_CLICKED) {
            cb_pad(id - IDC_PAD_BASE);
            return 0;
        }
        switch (id) {
        case IDC_BTN_RUN:   cb_run();   return 0;
        case IDC_BTN_CLEAR: cb_clear(); return 0;
        case IDC_COMBO_PROBLEM:
            if (code == CBN_SELCHANGE) cb_problem_changed();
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
    int y = 10;
    const int lx = 10, lw = 74;
    const int ex = 90, ew = 396;
    const int rh = 26;

    mk_ctl("STATIC", "problem", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND cp = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                      ex, y, ew, 100, IDC_COMBO_PROBLEM);
    SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)"Differentiate tabulated data (finite differences)");
    SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)"Integrate f(x) over [a, b]");
    SendMessage(cp, CB_SETCURSEL, 1, 0);
    y += rh;
    mk_ctl("STATIC", "solver", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
           ex, y, ew, 160, IDC_COMBO_SOLVER);
    y += rh + 2;

    /* differentiation inputs: data table + x*                              */
    mk_ctl("STATIC", "data x, y", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT",
           "1.0, 7.989\r\n1.1, 8.403\r\n1.2, 8.781\r\n1.3, 9.129\r\n"
           "1.4, 9.451\r\n1.5, 9.750\r\n1.6, 10.031",
           WS_BORDER | ES_MULTILINE | ES_AUTOVSCROLL | WS_VSCROLL,
           ex, y, ew, 96, IDC_EDIT_TABLE);
    y += 100;
    mk_ctl("STATIC", "x* =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1.1", WS_BORDER | ES_AUTOHSCROLL, ex, y, 124, 22,
           IDC_EDIT_XSTAR);
    y += rh + 2;

    /* integration inputs: f(x), limits, settings                           */
    mk_ctl("STATIC", "f(x) =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "exp(-x^2)", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_FX);
    y += rh;
    mk_ctl("STATIC", "a  b  n", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0", WS_BORDER, ex, y, 124, 22, IDC_EDIT_A);
    mk_ctl("EDIT", "1", WS_BORDER, ex + 136, y, 124, 22, IDC_EDIT_B);
    mk_ctl("EDIT", "10", WS_BORDER, ex + 272, y, 124, 22, IDC_EDIT_N);
    y += rh;
    mk_ctl("STATIC", "romb tol/lev", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1e-10", WS_BORDER, ex, y, 124, 22, IDC_EDIT_TOL);
    mk_ctl("EDIT", "12", WS_BORDER, ex + 136, y, 60, 22, IDC_EDIT_LEV);
    mk_ctl("STATIC", "GL pts", SS_RIGHT, ex + 204, y + 4, 56, 18, 0);
    mk_ctl("EDIT", "5", WS_BORDER, ex + 268, y, 60, 22, IDC_EDIT_GLN);
    y += rh + 4;

    mk_ctl("BUTTON", "Hold previous result (overlay)", BS_AUTOCHECKBOX,
           ex, y, 230, 22, IDC_CHECK_HOLD);
    mk_ctl("BUTTON", "COMPUTE", BS_PUSHBUTTON, ex + 240, y - 2, 84, 26,
           IDC_BTN_RUN);
    mk_ctl("BUTTON", "CLEAR", BS_PUSHBUTTON, ex + 330, y - 2, 66, 26,
           IDC_BTN_CLEAR);
    y += rh + 6;

    mk_ctl("STATIC", "keypad - types into f(x):", SS_LEFT, lx, y, 300, 16, 0);
    y += 18;
    for (int i = 0; i < NPAD; i++) {
        int col = i % 8, row = i / 8;
        mk_ctl("BUTTON", PAD[i].label, BS_PUSHBUTTON,
               lx + col * 60, y + row * 27, 56, 24, IDC_PAD_BASE + i);
    }
    y += (NPAD / 8) * 27 + 8;

    mk_ctl("EDIT", "pick a problem + solver, enter data, press COMPUTE",
           WS_BORDER | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL | WS_VSCROLL,
           lx, y, PANEL_W - 25, 230, IDC_STATUS);

    cb_problem_changed();
}

int main(void) {
    WNDCLASSA wc = {0};
    wc.lpfnWndProc = main_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "DiffIntGuiMainWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName,
                              "Numerical Differentiation & Integration Lab",
                              WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                              CW_USEDEFAULT, CW_USEDEFAULT, 1250, 820,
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
