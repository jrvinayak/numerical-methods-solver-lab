/* =============================================================================
 * interp_gui.c
 *
 * GUI lab for INTERPOLATION AND APPROXIMATION.
 *
 * Given a table of data points (x_i, y_i) the app builds an interpolating
 * function P(x), evaluates it at a requested point x*, and draws BOTH the
 * data points (markers) and the interpolant (smooth curve) in the embedded
 * plot. Previous results can be HELD (overlaid) to compare methods.
 *
 * METHODS (solver drop-down)
 *   Unevenly spaced points:
 *     - Lagrange interpolation
 *     - Newton divided difference interpolation
 *   Evenly spaced points (uniform step h is verified first):
 *     - Newton FORWARD  difference interpolation (best near the table top)
 *     - Newton BACKWARD difference interpolation (best near the table end)
 *   Piecewise:
 *     - Cubic spline interpolation (natural or clamped end conditions -
 *       the "solver settings" of this app)
 *
 * DATA ENTRY
 *   The table is a two-column list, ONE POINT PER LINE:  "x, y"  (comma or
 *   spaces). This is the same idea as a time-series table: first column is
 *   the abscissa (x or time), second column the value.
 *   Convenience: the FILL button tabulates any f(x) typed with the
 *   CALCULATOR KEYPAD (digits, arithmetic, x y z t, trig/inverse trig,
 *   hyperbolic, exp/ln/log, sqrt, abs, magnitude mag(a,b), angle ang(a,b),
 *   sign, pi, e) over [a, b] with n points - handy for experiments.
 *
 * PROGRAM STRUCTURE
 *   main() creates the window and pumps messages; the window procedure
 *   dispatches to callbacks:
 *     WM_COMMAND(INTERPOLATE) -> cb_solve()  : parse table -> run method ->
 *                                              fill plot model + report
 *     WM_COMMAND(FILL)        -> cb_fill()   : tabulate f(x) into the table
 *     WM_COMMAND(CLEAR)       -> cb_clear()
 *     WM_COMMAND(keypad)      -> cb_pad()
 *     WM_PAINT                -> cb_paint()
 *   Every numerical method is a pure C function without GUI code.
 *
 * METHOD NOTES (details at each function)
 *   All polynomial methods build THE SAME degree n-1 polynomial through n
 *   points - they differ in construction cost, numerical behavior and in
 *   what intermediate quantities (difference tables) they expose. The
 *   cubic spline instead is piecewise cubic with continuous S, S', S'' -
 *   it avoids the wild oscillation (Runge phenomenon) of one high-degree
 *   polynomial through many points.
 *
 * FILE LAYOUT
 *   1. Constants, control IDs, globals
 *   2. Expression engine (for the FILL helper + keypad)
 *   3. Plot model (curves, live + held runs)
 *   4. Interpolation methods
 *   5. Input parsing (data table, numbers)
 *   6. Output callbacks (paint, status)
 *   7. Button callbacks (fill, solve, clear, pad)
 *   8. Window procedure + control creation + main
 *
 * Build:  gcc -std=c99 interp_gui.c -o interp_gui.exe -lgdi32 -luser32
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

#define MAX_PTS     600           /* points per plotted curve                */
#define MAX_CURVES  4
#define MAX_HELD    6

#define IDC_EDIT_TABLE   201      /* the two-column data table               */
#define IDC_COMBO_SOLVER 202
#define IDC_EDIT_XSTAR   203      /* evaluation point x*                     */
#define IDC_COMBO_BC     204      /* spline end condition                    */
#define IDC_EDIT_FP0     205      /* clamped S'(x_0)                         */
#define IDC_EDIT_FPN     206      /* clamped S'(x_n)                         */
#define IDC_EDIT_FX      207      /* f(x) for the FILL helper                */
#define IDC_EDIT_GA      208      /* fill range start                        */
#define IDC_EDIT_GB      209      /* fill range end                          */
#define IDC_EDIT_GN      210      /* fill point count                        */
#define IDC_BTN_FILL     211
#define IDC_CHECK_HOLD   212
#define IDC_BTN_SOLVE    213
#define IDC_BTN_CLEAR    214
#define IDC_STATUS       215

#define IDC_PAD_BASE     700

static HWND g_hwnd = NULL;
static HWND g_ctl[32];
#define CTL(id) g_ctl[(id) - 200]
static HWND g_expr_target = NULL;

enum { M_LAGRANGE = 0, M_DIVDIFF = 1, M_FORWARD = 2, M_BACKWARD = 3,
       M_SPLINE = 4 };
static const char *SOLVER_NAMES[] = {
    "Uneven | Lagrange interpolation",
    "Uneven | Newton divided difference",
    "Even   | Newton forward difference",
    "Even   | Newton backward difference",
    "Spline | Cubic spline (see end condition)",
};
#define NUM_SOLVERS 5

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150), RGB(0, 150, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

static int finite_d(double v) {
    return (v == v) && (v < 1e308) && (v > -1e308);
}

/* =============================================================================
 * 2. EXPRESSION ENGINE - identical design to eq_gui.c: a recursive-descent
 * parser compiles the text ONCE into postfix opcodes, a stack machine then
 * evaluates it cheaply for every tabulated sample. See eq_gui.c for the
 * full grammar; supported names: sin cos tan asin acos atan atan2 sinh cosh
 * tanh exp ln log log10 sqrt abs sign mag ang, constants pi e, vars x y z t.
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
 * 3. PLOT MODEL - identical to eq_gui.c: a run holds a few curves, each
 * drawn as a polyline or as circular markers; live run + held overlays.
 * ===========================================================================*/
typedef struct {
    int n, marker;
    double x[MAX_PTS], y[MAX_PTS];
} Curve;

typedef struct {
    int ncurves;
    char xlabel[24], ylabel[40];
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
 * 4. INTERPOLATION METHODS - pure functions, no GUI code.
 * ===========================================================================*/

/* LAGRANGE INTERPOLATION (unevenly spaced points)
 * The unique degree n-1 polynomial through n points written as
 *      P(x) = sum_i  y_i * L_i(x),
 *      L_i(x) = prod_{j != i} (x - x_j)/(x_i - x_j)
 * Each basis polynomial L_i is 1 at x_i and 0 at every other node, so P
 * passes through all points by construction. Cost O(n^2) PER EVALUATION -
 * fine here, but Newton's form below is cheaper when evaluating often.     */
static double lagrange_eval(const double *xs, const double *ys, int n,
                             double x) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double li = 1.0;
        for (int j = 0; j < n; j++)
            if (j != i) li *= (x - xs[j]) / (xs[i] - xs[j]);
        sum += ys[i] * li;
    }
    return sum;
}

/* NEWTON DIVIDED DIFFERENCES (unevenly spaced points)
 * Recursive definition:
 *      f[x_i]           = y_i
 *      f[x_i..x_{i+k}]  = (f[x_{i+1}..x_{i+k}] - f[x_i..x_{i+k-1}])
 *                         / (x_{i+k} - x_i)
 * The polynomial in Newton form uses the TOP DIAGONAL of the table:
 *      P(x) = f[x0] + f[x0,x1](x-x0) + f[x0,x1,x2](x-x0)(x-x1) + ...
 * Build once O(n^2), evaluate with Horner-like nesting O(n). Adding a new
 * data point only appends one term - a key practical advantage.
 * dd[k][i] = f[x_i .. x_{i+k}]; coef[k] = dd[k][0].                         */
static void divdiff_build(const double *xs, const double *ys, int n,
                           double dd[MAX_DATA][MAX_DATA], double *coef) {
    for (int i = 0; i < n; i++) dd[0][i] = ys[i];
    for (int k = 1; k < n; k++)
        for (int i = 0; i + k < n; i++)
            dd[k][i] = (dd[k-1][i+1] - dd[k-1][i]) / (xs[i+k] - xs[i]);
    for (int k = 0; k < n; k++) coef[k] = dd[k][0];
}

static double newton_dd_eval(const double *xs, const double *coef, int n,
                              double x) {
    /* nested (Horner) form: P = c0 + (x-x0)(c1 + (x-x1)(c2 + ...))          */
    double p = coef[n - 1];
    for (int k = n - 2; k >= 0; k--)
        p = coef[k] + (x - xs[k]) * p;
    return p;
}

/* FORWARD / BACKWARD DIFFERENCE TABLE (evenly spaced points)
 * With uniform step h these are just differences of neighbours:
 *      forward   D^k y_i = D^{k-1} y_{i+1} - D^{k-1} y_i   (same array!)
 * The BACKWARD differences of the LAST point are the same numbers read
 * along the bottom of the forward table: grad^k y_n = D^k y_{n-k}.
 * ft[k][i] = D^k y_i.                                                       */
static void fdiff_build(const double *ys, int n,
                         double ft[MAX_DATA][MAX_DATA]) {
    for (int i = 0; i < n; i++) ft[0][i] = ys[i];
    for (int k = 1; k < n; k++)
        for (int i = 0; i + k < n; i++)
            ft[k][i] = ft[k-1][i+1] - ft[k-1][i];
}

/* NEWTON FORWARD DIFFERENCE FORMULA
 * With s = (x - x0)/h:
 *      P(x) = y0 + s D y0 + s(s-1)/2! D^2 y0 + s(s-1)(s-2)/3! D^3 y0 + ...
 * i.e. the binomial series  sum_k C(s,k) D^k y0. Most accurate for x near
 * the TOP of the table (small s) because the terms then decay fastest.     */
static double newton_forward_eval(double x0, double h,
                                   double ft[MAX_DATA][MAX_DATA], int n,
                                   double x) {
    double s = (x - x0) / h;
    double p = ft[0][0];          /* y0                                     */
    double term = 1.0;
    for (int k = 1; k < n; k++) {
        term *= (s - (k - 1)) / k;                  /* C(s,k) built up      */
        p += term * ft[k][0];                       /* * D^k y0             */
    }
    return p;
}

/* NEWTON BACKWARD DIFFERENCE FORMULA
 * With s = (x - x_n)/h (negative inside the table):
 *      P(x) = y_n + s grad y_n + s(s+1)/2! grad^2 y_n + ...
 * grad^k y_n = ft[k][n-1-k] (bottom edge of the forward table). Most
 * accurate near the END of the table.                                       */
static double newton_backward_eval(const double *xs, double h,
                                    double ft[MAX_DATA][MAX_DATA], int n,
                                    double x) {
    double s = (x - xs[n - 1]) / h;
    double p = ft[0][n - 1];      /* y_n                                    */
    double term = 1.0;
    for (int k = 1; k < n; k++) {
        term *= (s + (k - 1)) / k;
        p += term * ft[k][n - 1 - k];
    }
    return p;
}

/* CUBIC SPLINE INTERPOLATION
 * A piecewise cubic S(x), one cubic per interval [x_i, x_{i+1}], glued so
 * that S, S' and S'' are continuous at the interior nodes. Working with the
 * unknown second derivatives M_i = S''(x_i), continuity of S' gives one
 * tridiagonal equation per interior node (h_i = x_{i+1} - x_i):
 *      h_{i-1} M_{i-1} + 2(h_{i-1}+h_i) M_i + h_i M_{i+1}
 *          = 6 [ (y_{i+1}-y_i)/h_i - (y_i-y_{i-1})/h_{i-1} ]
 * Two more equations come from the END CONDITIONS (solver setting):
 *      natural : M_0 = M_n = 0            (spline straightens at the ends)
 *      clamped : S'(x_0)=fp0, S'(x_n)=fpn (user-given slopes)
 * The tridiagonal system is solved with the Thomas algorithm O(n).
 * bc: 0 = natural, 1 = clamped.                                             */
static int spline_build(const double *xs, const double *ys, int n,
                         int bc, double fp0, double fpn, double *M) {
    double h[MAX_DATA];
    double a[MAX_DATA], b[MAX_DATA], c[MAX_DATA], d[MAX_DATA];

    for (int i = 0; i < n - 1; i++) {
        h[i] = xs[i + 1] - xs[i];
        if (h[i] <= 0) return -1;                   /* x must increase      */
    }

    /* assemble the tridiagonal system  a_i M_{i-1} + b_i M_i + c_i M_{i+1} */
    if (bc == 0) {                                  /* natural ends         */
        b[0] = 1.0; c[0] = 0.0; d[0] = 0.0;                 /* M_0 = 0      */
        a[n-1] = 0.0; b[n-1] = 1.0; d[n-1] = 0.0;           /* M_n = 0      */
    } else {                                        /* clamped ends         */
        /* from S'(x_0) = fp0:  2 h_0 M_0 + h_0 M_1 = 6((y1-y0)/h0 - fp0)   */
        b[0] = 2.0 * h[0]; c[0] = h[0];
        d[0] = 6.0 * ((ys[1] - ys[0]) / h[0] - fp0);
        /* from S'(x_n) = fpn:  h_{n-1} M_{n-1} + 2 h_{n-1} M_n = ...       */
        a[n-1] = h[n-2]; b[n-1] = 2.0 * h[n-2];
        d[n-1] = 6.0 * (fpn - (ys[n-1] - ys[n-2]) / h[n-2]);
    }
    for (int i = 1; i < n - 1; i++) {               /* interior continuity  */
        a[i] = h[i-1];
        b[i] = 2.0 * (h[i-1] + h[i]);
        c[i] = h[i];
        d[i] = 6.0 * ((ys[i+1] - ys[i]) / h[i] - (ys[i] - ys[i-1]) / h[i-1]);
    }

    /* Thomas algorithm: forward sweep eliminates a_i, back substitution    */
    for (int i = 1; i < n; i++) {
        double m = a[i] / b[i-1];
        b[i] -= m * c[i-1];
        d[i] -= m * d[i-1];
    }
    M[n-1] = d[n-1] / b[n-1];
    for (int i = n - 2; i >= 0; i--)
        M[i] = (d[i] - c[i] * M[i+1]) / b[i];
    return 0;
}

/* evaluate the spline: find the interval by linear scan (n is small), then
 * use the standard cubic in terms of M_i, M_{i+1}                           */
static double spline_eval(const double *xs, const double *ys, const double *M,
                           int n, double x) {
    int i = 0;
    if (x <= xs[0]) i = 0;
    else if (x >= xs[n-1]) i = n - 2;
    else
        for (i = 0; i < n - 2; i++)
            if (x >= xs[i] && x <= xs[i+1]) break;

    double h = xs[i+1] - xs[i];
    double A = xs[i+1] - x, B = x - xs[i];
    return M[i] * A * A * A / (6.0 * h)
         + M[i+1] * B * B * B / (6.0 * h)
         + (ys[i] / h - M[i] * h / 6.0) * A
         + (ys[i+1] / h - M[i+1] * h / 6.0) * B;
}

/* =============================================================================
 * 5. INPUT PARSING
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

/* Parse the two-column table: one "x , y" pair per line (commas, spaces or
 * tabs). Points are then SORTED by x (insertion sort - n is tiny) because
 * every method here assumes ascending abscissae. Duplicate x is an error.  */
static int parse_table(double *xs, double *ys, int *n_out, char *err,
                        int errsize) {
    static char text[MAX_LINE];
    get_edit(IDC_EDIT_TABLE, text, sizeof(text));

    int n = 0;
    char *line = text;
    while (line && *line) {
        char *nl = strpbrk(line, "\r\n");
        if (nl) *nl = '\0';

        double vx, vy;
        char *ptr = line;
        while (*ptr == ' ' || *ptr == '\t') ptr++;
        if (*ptr) {                                 /* skip blank lines     */
            char *end;
            vx = strtod(ptr, &end);
            if (end == ptr) { snprintf(err, errsize, "bad x in line '%s'", line); return -1; }
            ptr = end;
            while (*ptr == ' ' || *ptr == '\t' || *ptr == ',') ptr++;
            vy = strtod(ptr, &end);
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

    for (int i = 1; i < n; i++) {                   /* sort ascending by x  */
        double kx = xs[i], ky = ys[i];
        int j = i - 1;
        while (j >= 0 && xs[j] > kx) {
            xs[j+1] = xs[j]; ys[j+1] = ys[j]; j--;
        }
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
 * 6. OUTPUT CALLBACKS - status text + plot painting (same scheme as
 * eq_gui.c: auto-scaled axes, zero lines, legend, held runs then live).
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
 * 7. BUTTON CALLBACKS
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

/* FILL: tabulate f(x) over [a,b] with n points into the table box           */
static void cb_fill(void) {
    char text[MAX_LINE], err[256];
    Expr f;
    double a, b;
    int n;

    get_edit(IDC_EDIT_FX, text, sizeof(text));
    if (expr_compile(text, &f, err, sizeof(err)) != 0) {
        cb_status("f(x) error: %s", err);
        return;
    }
    if (get_edit_double(IDC_EDIT_GA, &a) != 0
        || get_edit_double(IDC_EDIT_GB, &b) != 0 || a >= b) {
        cb_status("error: fill range needs a < b");
        return;
    }
    if (get_edit_int(IDC_EDIT_GN, &n) != 0 || n < 2 || n > MAX_DATA) {
        cb_status("error: fill count must be 2..%d", MAX_DATA);
        return;
    }
    static char out[MAX_LINE];
    out[0] = '\0';
    for (int i = 0; i < n; i++) {
        double x = a + (b - a) * i / (n - 1);
        sappend(out, sizeof(out), "%.10g, %.10g\r\n",
                x, expr_eval(&f, x, 0, 0, 0));
    }
    SetWindowTextA(CTL(IDC_EDIT_TABLE), out);
    cb_status("table filled with %d samples of f(x) on [%g, %g]", n, a, b);
}

/* INTERPOLATE: parse table -> run the chosen method -> plot + report        */
static void cb_solve(void) {
    char err[256];
    double xs[MAX_DATA], ys[MAX_DATA];
    int n;

    int method = (int)SendMessage(CTL(IDC_COMBO_SOLVER), CB_GETCURSEL, 0, 0);
    if (method < 0 || method >= NUM_SOLVERS) { cb_status("pick a method"); return; }

    if (parse_table(xs, ys, &n, err, sizeof(err)) != 0) {
        cb_status("table error: %s", err);
        return;
    }
    double xstar;
    if (get_edit_double(IDC_EDIT_XSTAR, &xstar) != 0) {
        cb_status("error: evaluation point x* must be a number");
        return;
    }

    /* method-specific preparation -------------------------------------- */
    static double dd[MAX_DATA][MAX_DATA];   /* divided / forward diff table */
    double coef[MAX_DATA], M[MAX_DATA];
    double h = xs[1] - xs[0];
    int bc = (int)SendMessage(CTL(IDC_COMBO_BC), CB_GETCURSEL, 0, 0);
    double fp0 = 0, fpn = 0;

    if (method == M_FORWARD || method == M_BACKWARD) {
        /* these formulas are ONLY valid on a uniform mesh - verify it      */
        for (int i = 1; i < n - 1; i++)
            if (fabs((xs[i+1] - xs[i]) - h) > 1e-9 * (1.0 + fabs(h))) {
                cb_status("error: x spacing is not uniform (h1=%.6g but "
                          "h%d=%.6g)\r\nuse Lagrange or divided differences "
                          "for uneven data", h, i + 1, xs[i+1] - xs[i]);
                return;
            }
        fdiff_build(ys, n, dd);
    } else if (method == M_DIVDIFF) {
        divdiff_build(xs, ys, n, dd, coef);
    } else if (method == M_SPLINE) {
        if (bc == 1) {                              /* clamped needs slopes */
            if (get_edit_double(IDC_EDIT_FP0, &fp0) != 0
                || get_edit_double(IDC_EDIT_FPN, &fpn) != 0) {
                cb_status("error: clamped spline needs S'(x0) and S'(xn)");
                return;
            }
        }
        if (spline_build(xs, ys, n, bc, fp0, fpn, M) != 0) {
            cb_status("error: spline build failed (x must strictly increase)");
            return;
        }
    }

    /* evaluate at x* and build the plot --------------------------------- */
    double pstar;
    switch (method) {
    case M_LAGRANGE: pstar = lagrange_eval(xs, ys, n, xstar); break;
    case M_DIVDIFF:  pstar = newton_dd_eval(xs, coef, n, xstar); break;
    case M_FORWARD:  pstar = newton_forward_eval(xs[0], h, dd, n, xstar); break;
    case M_BACKWARD: pstar = newton_backward_eval(xs, h, dd, n, xstar); break;
    default:         pstar = spline_eval(xs, ys, M, n, xstar); break;
    }

    /* HOLD bookkeeping */
    if (SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED)
        hold_live_run();
    else
        g_have_live = 0;

    memset(&g_live, 0, sizeof(g_live));
    snprintf(g_live.xlabel, sizeof(g_live.xlabel), "x");
    snprintf(g_live.ylabel, sizeof(g_live.ylabel), "%s",
             SOLVER_NAMES[method]);

    /* curve 1: the interpolant sampled densely (include x* in the range)   */
    double lo = (xstar < xs[0]) ? xstar : xs[0];
    double hi = (xstar > xs[n-1]) ? xstar : xs[n-1];
    curve_add(&g_live, 0);
    for (int i = 0; i < MAX_PTS - 1; i++) {
        double x = lo + (hi - lo) * i / (MAX_PTS - 2);
        double y;
        switch (method) {
        case M_LAGRANGE: y = lagrange_eval(xs, ys, n, x); break;
        case M_DIVDIFF:  y = newton_dd_eval(xs, coef, n, x); break;
        case M_FORWARD:  y = newton_forward_eval(xs[0], h, dd, n, x); break;
        case M_BACKWARD: y = newton_backward_eval(xs, h, dd, n, x); break;
        default:         y = spline_eval(xs, ys, M, n, x); break;
        }
        curve_push(&g_live, x, y);
    }
    /* curve 2: the data points; curve 3: the queried point                 */
    curve_add(&g_live, 1);
    for (int i = 0; i < n; i++) curve_push(&g_live, xs[i], ys[i]);
    curve_add(&g_live, 1);
    curve_push(&g_live, xstar, pstar);
    g_have_live = 1;

    /* report: value + the method's characteristic table ------------------ */
    static char rep[8192];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "%s\r\nn = %d points\r\n\r\n"
            "P(x* = %.10g) = %.12g\r\n\r\n",
            SOLVER_NAMES[method], n, xstar, pstar);

    if (method == M_DIVDIFF) {
        sappend(rep, sizeof(rep),
                "Newton coefficients (top diagonal of the table):\r\n");
        for (int k = 0; k < n && k < 12; k++)
            sappend(rep, sizeof(rep), "  f[x0..x%d] = %.10g\r\n", k, coef[k]);
    } else if (method == M_FORWARD || method == M_BACKWARD) {
        sappend(rep, sizeof(rep), "uniform step h = %.10g\r\n"
                "difference table (columns D^1..D^%d):\r\n",
                h, (n - 1 < 6) ? n - 1 : 6);
        for (int i = 0; i < n && i < 12; i++) {
            sappend(rep, sizeof(rep), "%9.4g |", ys[i]);
            for (int k = 1; k < n - i && k <= 6; k++)
                sappend(rep, sizeof(rep), " %9.4g", dd[k][i]);
            sappend(rep, sizeof(rep), "\r\n");
        }
    } else if (method == M_SPLINE) {
        sappend(rep, sizeof(rep), "end condition: %s\r\n"
                "second derivatives M_i = S''(x_i):\r\n",
                bc == 1 ? "clamped" : "natural");
        for (int i = 0; i < n && i < 12; i++)
            sappend(rep, sizeof(rep), "  M%-2d = %.8g\r\n", i, M[i]);
    } else {
        sappend(rep, sizeof(rep),
                "P(x) = sum of y_i * L_i(x) with Lagrange basis L_i.\r\n");
    }
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* =============================================================================
 * 8. WINDOW PROCEDURE, CONTROL CREATION, MAIN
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
        case IDC_BTN_SOLVE: cb_solve(); return 0;
        case IDC_BTN_FILL:  cb_fill();  return 0;
        case IDC_BTN_CLEAR: cb_clear(); return 0;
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

    /* data table: two columns, one point per line                          */
    mk_ctl("STATIC", "data x, y", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT",
           "0, 0\r\n0.5, 0.4794\r\n1, 0.8415\r\n1.5, 0.9975\r\n2, 0.9093",
           WS_BORDER | ES_MULTILINE | ES_AUTOVSCROLL | WS_VSCROLL,
           ex, y, ew, 108, IDC_EDIT_TABLE);
    y += 112;

    /* FILL helper: f(x) + range + count                                    */
    mk_ctl("STATIC", "f(x) =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "sin(x)", WS_BORDER | ES_AUTOHSCROLL, ex, y, ew, 22, IDC_EDIT_FX);
    y += rh;
    mk_ctl("STATIC", "fill a,b,n", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0", WS_BORDER, ex, y, 90, 22, IDC_EDIT_GA);
    mk_ctl("EDIT", "2", WS_BORDER, ex + 100, y, 90, 22, IDC_EDIT_GB);
    mk_ctl("EDIT", "5", WS_BORDER, ex + 200, y, 60, 22, IDC_EDIT_GN);
    mk_ctl("BUTTON", "FILL TABLE from f(x)", BS_PUSHBUTTON,
           ex + 270, y - 1, 126, 24, IDC_BTN_FILL);
    y += rh + 4;

    /* method + evaluation point                                            */
    mk_ctl("STATIC", "method", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND combo = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                         ex, y, ew, 160, IDC_COMBO_SOLVER);
    for (int i = 0; i < NUM_SOLVERS; i++)
        SendMessageA(combo, CB_ADDSTRING, 0, (LPARAM)SOLVER_NAMES[i]);
    SendMessage(combo, CB_SETCURSEL, 0, 0);
    y += rh;
    mk_ctl("STATIC", "x* =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "0.75", WS_BORDER | ES_AUTOHSCROLL, ex, y, 124, 22, IDC_EDIT_XSTAR);
    y += rh;

    /* spline settings                                                      */
    mk_ctl("STATIC", "spline end", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND bcc = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST,
                       ex, y, 150, 90, IDC_COMBO_BC);
    SendMessageA(bcc, CB_ADDSTRING, 0, (LPARAM)"natural (M0=Mn=0)");
    SendMessageA(bcc, CB_ADDSTRING, 0, (LPARAM)"clamped (slopes)");
    SendMessage(bcc, CB_SETCURSEL, 0, 0);
    mk_ctl("STATIC", "S'(x0) S'(xn)", SS_RIGHT, ex + 156, y + 4, 74, 18, 0);
    mk_ctl("EDIT", "1", WS_BORDER, ex + 236, y, 74, 22, IDC_EDIT_FP0);
    mk_ctl("EDIT", "-0.4", WS_BORDER, ex + 318, y, 74, 22, IDC_EDIT_FPN);
    y += rh + 4;

    /* hold + buttons                                                       */
    mk_ctl("BUTTON", "Hold previous result (overlay)", BS_AUTOCHECKBOX,
           ex, y, 230, 22, IDC_CHECK_HOLD);
    mk_ctl("BUTTON", "INTERPOLATE", BS_PUSHBUTTON, ex + 240, y - 2, 100, 26,
           IDC_BTN_SOLVE);
    mk_ctl("BUTTON", "CLEAR", BS_PUSHBUTTON, ex + 346, y - 2, 50, 26,
           IDC_BTN_CLEAR);
    y += rh + 6;

    /* keypad                                                               */
    mk_ctl("STATIC", "keypad - types into f(x):", SS_LEFT, lx, y, 300, 16, 0);
    y += 18;
    for (int i = 0; i < NPAD; i++) {
        int col = i % 8, row = i / 8;
        mk_ctl("BUTTON", PAD[i].label, BS_PUSHBUTTON,
               lx + col * 60, y + row * 27, 56, 24, IDC_PAD_BASE + i);
    }
    y += (NPAD / 8) * 27 + 8;

    /* status / results                                                     */
    mk_ctl("EDIT", "enter or FILL the data table, pick a method, press "
           "INTERPOLATE",
           WS_BORDER | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL | WS_VSCROLL,
           lx, y, PANEL_W - 25, 210, IDC_STATUS);
}

int main(void) {
    WNDCLASSA wc = {0};
    wc.lpfnWndProc = main_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "InterpGuiMainWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName,
                              "Interpolation & Approximation Lab",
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
