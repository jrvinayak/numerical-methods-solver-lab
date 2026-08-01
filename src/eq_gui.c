/* =============================================================================
 * eq_gui.c
 *
 * GUI lab for SOLVING EQUATIONS AND EIGENVALUE PROBLEMS.
 *
 * Three problem families, selectable from the "problem" drop-down; each
 * family repopulates the "solver" drop-down with its own methods:
 *
 *   1. ALGEBRAIC / TRANSCENDENTAL EQUATION  f(x) = 0
 *        - Method of False Position (regula falsi, bracketing)
 *        - Newton-Raphson method   (tangent iteration)
 *        - General Iteration method (fixed point x = g(x))
 *
 *   2. LINEAR SYSTEM  A x = b
 *        - Direct: Gauss Elimination (forward elim + back substitution)
 *        - Direct: Gauss-Jordan     (reduce to identity)
 *        - Direct: Inverse of A by Gauss-Jordan, then x = A^-1 b
 *        - Iterative: Gauss-Jacobi
 *        - Iterative: Gauss-Seidel
 *
 *   3. EIGENVALUE PROBLEM  A v = lambda v
 *        - Power Method (dominant eigenvalue + eigenvector)
 *
 * GUI LAYOUT (one window)
 *   left  : control panel - problem/solver drop-downs, input text boxes,
 *           a CALCULATOR-STYLE KEYPAD to type mathematical expressions
 *           (digits, arithmetic, variables x y z t, trigonometric, inverse
 *           trig, hyperbolic, exponential/logarithmic, absolute value,
 *           magnitude mag(a,b), angle ang(a,b), sqrt, sign, pi, e),
 *           solver settings (tolerance, max iterations), a HOLD checkbox,
 *           SOLVE / CLEAR buttons and a multi-line status/result area.
 *   right : embedded plot panel. What is plotted depends on the problem:
 *           - root finding    : the curve f(x), the y=0 axis, every iterate
 *                               marked on the curve, final root highlighted;
 *           - iterative linear: log10 of the residual ||Ax-b|| vs iteration
 *                               (a straight line here means linear
 *                               convergence);
 *           - direct linear   : the solution components x_i vs index i;
 *           - power method    : eigenvalue estimate vs iteration.
 *           HOLD overlays the previous result so different solvers /
 *           settings can be compared; CLEAR wipes the plot.
 *
 * EXPRESSION ENGINE
 *   Text such as  "x^3 - 2*x - 5 + sin(x)"  is COMPILED ONCE by a recursive
 *   descent parser into a postfix (RPN) program which is then EVALUATED with
 *   a tiny stack machine - fast enough to be called thousands of times while
 *   plotting or iterating. Grammar (standard precedence, ^ binds tightest
 *   and is right-associative):
 *       expr  := term  (('+'|'-') term)*
 *       term  := unary (('*'|'/') unary)*
 *       unary := ('+'|'-') unary | power
 *       power := atom ('^' unary)?
 *       atom  := number | pi | e | x|y|z|t | fn '(' expr [',' expr] ')'
 *                | '(' expr ')'
 *
 * PROGRAM STRUCTURE (mirrors ode_gui.c)
 *   main() only creates the window and pumps messages; everything else is
 *   callbacks reached from the window procedure:
 *       WM_COMMAND(SOLVE) -> cb_solve()  : parse inputs -> dispatch to the
 *                                          selected solver FUNCTION -> fill
 *                                          the plot model + status text
 *       WM_COMMAND(CLEAR) -> cb_clear()
 *       WM_COMMAND(pad)   -> cb_pad()    : insert keypad text into the
 *                                          expression box that last had focus
 *       WM_PAINT          -> cb_paint()  : draws the plot model
 *   Every numerical method is a plain C function (no GUI code inside) so it
 *   can be unit-tested or reused; the GUI only marshals text <-> numbers.
 *
 * FILE LAYOUT
 *   1. Constants, control IDs, globals
 *   2. Expression engine (compile + evaluate)
 *   3. Generic plot model (curves of x/y points, live + held runs)
 *   4. Root-finding solvers        (false position, Newton, fixed point)
 *   5. Linear-system solvers       (Gauss elim, Gauss-Jordan, inverse,
 *                                   Jacobi, Seidel)
 *   6. Eigenvalue solver           (power method)
 *   7. Input parsing helpers       (bracket matrices, numbers)
 *   8. Output callbacks            (cb_paint, status printf)
 *   9. Button callbacks            (cb_solve, cb_clear, cb_pad)
 *  10. Window procedure + control creation + main
 *
 * Build:  gcc -std=c99 eq_gui.c -o eq_gui.exe -lgdi32 -luser32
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

#define PANEL_W   500             /* control panel width [px]                */
#define MAX_LINE  4096            /* text-box buffer                         */
#define MAX_N     10              /* max linear-system / eigen dimension     */
#define MAX_ITERS 500             /* hard cap on logged iterations           */

/* plot model capacities */
#define MAX_PTS     600           /* points per curve                        */
#define MAX_CURVES  4             /* curves per run                          */
#define MAX_HELD    6             /* overlaid previous runs                  */

/* control IDs (g_ctl slots are id-200) */
#define IDC_COMBO_PROBLEM 201
#define IDC_COMBO_SOLVER  202
#define IDC_EDIT_FX       203     /* f(x) expression                         */
#define IDC_EDIT_GX       204     /* g(x) expression for fixed point         */
#define IDC_EDIT_A        205     /* bracket left  / scan start              */
#define IDC_EDIT_B        206     /* bracket right / scan end                */
#define IDC_EDIT_X0       207     /* initial guess (scalar)                  */
#define IDC_EDIT_MATA     208     /* matrix A                                */
#define IDC_EDIT_VECB     209     /* vector b                                */
#define IDC_EDIT_XV0      210     /* initial vector (iterative/power)        */
#define IDC_EDIT_TOL      211
#define IDC_EDIT_MAXIT    212
#define IDC_CHECK_HOLD    213
#define IDC_BTN_SOLVE     214
#define IDC_BTN_CLEAR     215
#define IDC_STATUS        216

#define IDC_PAD_BASE      700     /* keypad buttons: 700..700+NPAD-1         */

static HWND g_hwnd = NULL;
static HWND g_ctl[32];
#define CTL(id) g_ctl[(id) - 200]

static HWND g_expr_target = NULL; /* expression box that last had the caret  */

/* problem families */
enum { PROB_ROOT = 0, PROB_LINEAR = 1, PROB_EIGEN = 2 };

/* solver ids inside each family (index into the solver combo)               */
enum { RT_FALSEPOS = 0, RT_NEWTON = 1, RT_FIXEDPOINT = 2 };
enum { LN_GAUSS = 0, LN_JORDAN = 1, LN_INVERSE = 2, LN_JACOBI = 3,
       LN_SEIDEL = 4 };
enum { EG_POWER = 0 };

static const char *SOLVERS_ROOT[] = {
    "Method of False Position (bracketing)",
    "Newton-Raphson Method (tangent)",
    "General Iteration x = g(x) (fixed point)",
};
static const char *SOLVERS_LINEAR[] = {
    "Direct | Gauss Elimination",
    "Direct | Gauss-Jordan",
    "Direct | Inverse of A by Gauss-Jordan",
    "Iterative | Gauss-Jacobi",
    "Iterative | Gauss-Seidel",
};
static const char *SOLVERS_EIGEN[] = {
    "Power Method (dominant eigenpair)",
};

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0),
    RGB(200, 120, 0), RGB(150, 0, 150), RGB(0, 150, 150)
};
#define PLOT_PALETTE_N ((int)(sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0])))

/* portable "is this a usable number" test (avoids C99 isfinite dependency)  */
static int finite_d(double v) {
    return (v == v) && (v < 1e308) && (v > -1e308);
}

/* =============================================================================
 * 2. EXPRESSION ENGINE
 *
 * expr_compile() turns the text into a postfix opcode program (one pass,
 * recursive descent, emitting operands/operators in evaluation order);
 * expr_eval() runs the program on a value stack. Unknown names, syntax
 * errors and arity mistakes are reported with a message for the status box.
 * ===========================================================================*/

enum {                            /* opcodes of the little stack machine     */
    EOP_NUM,                      /* push literal (value in num[])           */
    EOP_X, EOP_Y, EOP_Z, EOP_T,   /* push variable                           */
    EOP_ADD, EOP_SUB, EOP_MUL, EOP_DIV, EOP_POW, EOP_NEG,
    EOP_SIN, EOP_COS, EOP_TAN, EOP_ASIN, EOP_ACOS, EOP_ATAN,
    EOP_SINH, EOP_COSH, EOP_TANH,
    EOP_EXP, EOP_LN, EOP_LOG10, EOP_SQRT, EOP_ABS, EOP_SIGN,
    EOP_ATAN2,                    /* 2-arg: atan2(y, x)                      */
    EOP_MAG,                      /* 2-arg: magnitude  sqrt(a^2 + b^2)       */
    EOP_ANG                       /* 2-arg: angle      atan2(b, a)           */
};

#define EXPR_MAX_OPS 256
typedef struct {
    int nops;
    unsigned char op[EXPR_MAX_OPS];
    double num[EXPR_MAX_OPS];     /* literal for EOP_NUM at same index       */
} Expr;

typedef struct {                  /* parser cursor + error report            */
    const char *s;
    int pos;
    int err;
    char msg[128];
    Expr *e;
} EParser;

/* one-or-two-argument named functions, longest names FIRST so that e.g.
 * "atan2" is not cut short as "atan", "sinh" not as "sin".                  */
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
    if (p->err) return;           /* keep the FIRST error message            */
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

static void parse_expr(EParser *p);    /* forward declaration               */

/* atom := number | constant | variable | fn(args) | (expr)                  */
static void parse_atom(EParser *p) {
    ep_skip_ws(p);
    char c = p->s[p->pos];

    if (c == '(') {                                        /* parenthesis   */
        p->pos++;
        parse_expr(p);
        if (ep_peek(p) != ')') { ep_error(p, "missing ')'"); return; }
        p->pos++;
        return;
    }
    if (isdigit((unsigned char)c) || c == '.') {           /* number literal */
        char *end;
        double v = strtod(&p->s[p->pos], &end);
        if (end == &p->s[p->pos]) { ep_error(p, "bad number"); return; }
        p->pos = (int)(end - p->s);
        ep_emit(p, EOP_NUM, v);
        return;
    }
    if (isalpha((unsigned char)c) || c == '_') {           /* identifier     */
        char name[16];
        int len = 0;
        while ((isalnum((unsigned char)p->s[p->pos]) || p->s[p->pos] == '_')
               && len < 15)
            name[len++] = (char)tolower((unsigned char)p->s[p->pos++]);
        name[len] = '\0';

        /* named functions (require an argument list) */
        for (int i = 0; i < FN_TABLE_N; i++) {
            if (strcmp(name, FN_TABLE[i].name) != 0) continue;
            if (ep_peek(p) != '(') { ep_error(p, "%s needs '('", name); return; }
            p->pos++;
            parse_expr(p);
            if (FN_TABLE[i].nargs == 2) {
                if (ep_peek(p) != ',') {
                    ep_error(p, "%s needs 2 arguments", name); return;
                }
                p->pos++;
                parse_expr(p);
            }
            if (ep_peek(p) != ')') { ep_error(p, "missing ')'"); return; }
            p->pos++;
            ep_emit(p, FN_TABLE[i].op, 0);
            return;
        }
        /* constants and variables */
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

/* power := atom ('^' unary)?   - right associative, so 2^3^2 = 2^(3^2)      */
static void parse_unary(EParser *p);
static void parse_power(EParser *p) {
    parse_atom(p);
    if (!p->err && ep_peek(p) == '^') {
        p->pos++;
        parse_unary(p);           /* right recursion gives right assoc       */
        ep_emit(p, EOP_POW, 0);
    }
}

/* unary := ('+'|'-') unary | power                                          */
static void parse_unary(EParser *p) {
    int c = ep_peek(p);
    if (c == '+') { p->pos++; parse_unary(p); return; }
    if (c == '-') { p->pos++; parse_unary(p); ep_emit(p, EOP_NEG, 0); return; }
    parse_power(p);
}

/* term := unary (('*'|'/') unary)*                                          */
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

/* expr := term (('+'|'-') term)*                                            */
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

/* compile 'src' into 'e'; returns 0 ok, -1 error (message into errmsg)      */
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

/* run the postfix program; domain errors just produce NaN/Inf which the
 * callers/plotter detect with finite_d().                                   */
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
 * 3. GENERIC PLOT MODEL
 *
 * A run is up to MAX_CURVES curves; each curve is a list of points drawn as
 * a polyline (marker==0) or as circular markers (marker==1). The plot
 * auto-scales both axes over live + held runs. HOLD moves the live run into
 * the held list before the next solve so results overlay.
 * ===========================================================================*/
typedef struct {
    int n;
    int marker;                   /* 0 = line, 1 = markers                   */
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
    if (g_held_count == MAX_HELD) {                        /* drop oldest   */
        memmove(&g_held[0], &g_held[1],
                (size_t)(MAX_HELD - 1) * sizeof(PlotRun));
        g_held_count--;
    }
    g_held[g_held_count++] = g_live;
    g_have_live = 0;
}

/* =============================================================================
 * 4. ROOT-FINDING SOLVERS  -  f(x) = 0
 *
 * Each solver logs its iterates into IterLog so the GUI can mark them on
 * the plot and print a per-iteration table in the status box.
 * ===========================================================================*/
typedef struct {
    int n;                        /* number of logged iterates               */
    double xk[MAX_ITERS];         /* iterate                                 */
    double fk[MAX_ITERS];         /* f(iterate)                              */
    int converged;
    double root;
} IterLog;

/* METHOD OF FALSE POSITION (regula falsi)
 * Keep a bracket [a,b] with f(a)*f(b) < 0. The next estimate is where the
 * SECANT through (a,f(a)) and (b,f(b)) crosses zero:
 *      xr = b - f(b)*(a - b) / (f(a) - f(b))
 * The endpoint whose f has the same sign as f(xr) is replaced, so the root
 * stays bracketed (guaranteed convergence, order ~1..1.6).                  */
static int solve_false_position(const Expr *f, double a, double b,
                                 double tol, int maxit, IterLog *log,
                                 char *err, int errsize) {
    double fa = expr_eval(f, a, 0, 0, 0);
    double fb = expr_eval(f, b, 0, 0, 0);
    if (!finite_d(fa) || !finite_d(fb)) {
        snprintf(err, errsize, "f is not finite at the bracket ends");
        return -1;
    }
    if (fa * fb > 0) {
        snprintf(err, errsize,
                 "f(a)=%.4g and f(b)=%.4g have the SAME sign - no bracket",
                 fa, fb);
        return -1;
    }
    double xr = a, xr_old;
    for (int k = 0; k < maxit && log->n < MAX_ITERS; k++) {
        xr_old = xr;
        xr = b - fb * (a - b) / (fa - fb);                 /* secant crossing */
        double fr = expr_eval(f, xr, 0, 0, 0);
        log->xk[log->n] = xr;
        log->fk[log->n] = fr;
        log->n++;
        if (fabs(fr) < tol || (k > 0 && fabs(xr - xr_old) < tol)) {
            log->converged = 1;
            log->root = xr;
            return 0;
        }
        if (fa * fr < 0) { b = xr; fb = fr; }              /* root in [a,xr] */
        else             { a = xr; fa = fr; }              /* root in [xr,b] */
    }
    log->root = xr;               /* best estimate even without convergence  */
    return 0;
}

/* NEWTON-RAPHSON METHOD
 * Linearize f at the current iterate and jump to the zero of the tangent:
 *      x_{k+1} = x_k - f(x_k) / f'(x_k)
 * Quadratic convergence near a simple root. f' is taken NUMERICALLY by a
 * central difference so the user only ever types f itself.                  */
static int solve_newton(const Expr *f, double x0, double tol, int maxit,
                         IterLog *log, char *err, int errsize) {
    double x = x0;
    for (int k = 0; k < maxit && log->n < MAX_ITERS; k++) {
        double fx = expr_eval(f, x, 0, 0, 0);
        double h = 1e-6 * (1.0 + fabs(x));                 /* scaled step    */
        double dfx = (expr_eval(f, x + h, 0, 0, 0)
                      - expr_eval(f, x - h, 0, 0, 0)) / (2.0 * h);
        log->xk[log->n] = x;
        log->fk[log->n] = fx;
        log->n++;
        if (!finite_d(fx) || !finite_d(dfx)) {
            snprintf(err, errsize, "f or f' not finite at x=%.6g", x);
            return -1;
        }
        if (fabs(fx) < tol) { log->converged = 1; log->root = x; return 0; }
        if (fabs(dfx) < 1e-14) {
            snprintf(err, errsize, "f'(x)=0 at x=%.6g - tangent is flat", x);
            return -1;
        }
        double x_new = x - fx / dfx;                       /* Newton update  */
        if (fabs(x_new - x) < tol) {
            log->xk[log->n] = x_new;
            log->fk[log->n] = expr_eval(f, x_new, 0, 0, 0);
            log->n++;
            log->converged = 1;
            log->root = x_new;
            return 0;
        }
        x = x_new;
    }
    log->root = x;
    return 0;
}

/* GENERAL ITERATION METHOD (fixed point)
 * Rewrite f(x)=0 as x = g(x) and iterate x_{k+1} = g(x_k). Converges when
 * |g'(x)| < 1 near the root (contraction mapping); diverges otherwise, so
 * we guard against blow-up. The user supplies g(x) in its own box.          */
static int solve_fixed_point(const Expr *g, double x0, double tol, int maxit,
                              IterLog *log, char *err, int errsize) {
    double x = x0;
    for (int k = 0; k < maxit && log->n < MAX_ITERS; k++) {
        double x_new = expr_eval(g, x, 0, 0, 0);
        log->xk[log->n] = x_new;
        log->fk[log->n] = x_new - x;                       /* step as "error" */
        log->n++;
        if (!finite_d(x_new) || fabs(x_new) > 1e12) {
            snprintf(err, errsize,
                     "iteration diverged at k=%d (|g'|>1 near the root?)", k);
            return -1;
        }
        if (fabs(x_new - x) < tol) {
            log->converged = 1;
            log->root = x_new;
            return 0;
        }
        x = x_new;
    }
    log->root = x;
    return 0;
}

/* =============================================================================
 * 5. LINEAR-SYSTEM SOLVERS  -  A x = b   (row-major n x n)
 * ===========================================================================*/

/* GAUSS ELIMINATION with partial pivoting.
 * Phase 1 (forward elimination): for each column k pick the largest pivot,
 * swap that row up, then subtract multiples of row k from the rows below so
 * every entry under the pivot becomes 0 -> upper triangular U.
 * Phase 2 (back substitution): solve from the last row upward.              */
static int gauss_elimination(int n, const double *A, const double *b,
                              double *x) {
    double a[MAX_N][MAX_N + 1];
    for (int i = 0; i < n; i++) {                          /* augmented [A|b] */
        for (int j = 0; j < n; j++) a[i][j] = A[i * n + j];
        a[i][n] = b[i];
    }
    for (int k = 0; k < n; k++) {
        int piv = k;                                       /* partial pivot  */
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < n; i++)
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        if (best < 1e-14) return -1;                       /* singular       */
        if (piv != k)
            for (int j = 0; j <= n; j++) {
                double t = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = t;
            }
        for (int i = k + 1; i < n; i++) {                  /* eliminate below */
            double m = a[i][k] / a[k][k];
            for (int j = k; j <= n; j++) a[i][j] -= m * a[k][j];
        }
    }
    for (int i = n - 1; i >= 0; i--) {                     /* back subst     */
        double s = a[i][n];
        for (int j = i + 1; j < n; j++) s -= a[i][j] * x[j];
        x[i] = s / a[i][i];
    }
    return 0;
}

/* GAUSS-JORDAN: like Gauss elimination but each pivot row is NORMALIZED to
 * 1 and the column is cleared BOTH above and below, so [A|b] ends up as
 * [I|x] - no back substitution needed (at ~50% more arithmetic).            */
static int gauss_jordan(int n, const double *A, const double *b, double *x) {
    double a[MAX_N][MAX_N + 1];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) a[i][j] = A[i * n + j];
        a[i][n] = b[i];
    }
    for (int k = 0; k < n; k++) {
        int piv = k;
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < n; i++)
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        if (best < 1e-14) return -1;
        if (piv != k)
            for (int j = 0; j <= n; j++) {
                double t = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = t;
            }
        double d = a[k][k];                                /* normalize row  */
        for (int j = 0; j <= n; j++) a[k][j] /= d;
        for (int i = 0; i < n; i++) {                      /* clear column   */
            if (i == k) continue;
            double m = a[i][k];
            for (int j = 0; j <= n; j++) a[i][j] -= m * a[k][j];
        }
    }
    for (int i = 0; i < n; i++) x[i] = a[i][n];
    return 0;
}

/* INVERSE BY GAUSS-JORDAN: run the same sweep on [A|I]; when the left block
 * becomes I the right block IS A^-1 (each column of A^-1 is the solution of
 * A c = e_i, all solved simultaneously). Then x = A^-1 b.                   */
static int gj_inverse(int n, const double *A, double *Ainv) {
    double a[MAX_N][2 * MAX_N];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) a[i][j] = A[i * n + j];
        for (int j = 0; j < n; j++) a[i][n + j] = (i == j) ? 1.0 : 0.0;
    }
    for (int k = 0; k < n; k++) {
        int piv = k;
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < n; i++)
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        if (best < 1e-14) return -1;
        if (piv != k)
            for (int j = 0; j < 2 * n; j++) {
                double t = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = t;
            }
        double d = a[k][k];
        for (int j = 0; j < 2 * n; j++) a[k][j] /= d;
        for (int i = 0; i < n; i++) {
            if (i == k) continue;
            double m = a[i][k];
            for (int j = 0; j < 2 * n; j++) a[i][j] -= m * a[k][j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) Ainv[i * n + j] = a[i][n + j];
    return 0;
}

/* residual 2-norm  ||A x - b||  used to monitor iterative convergence       */
static double residual_norm(int n, const double *A, const double *b,
                             const double *x) {
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        double r = -b[i];
        for (int j = 0; j < n; j++) r += A[i * n + j] * x[j];
        s += r * r;
    }
    return sqrt(s);
}

/* GAUSS-JACOBI: solve row i for x_i using only PREVIOUS-sweep values:
 *      x_i^(k+1) = ( b_i - sum_{j != i} a_ij x_j^(k) ) / a_ii
 * All components update "simultaneously" (needs the old vector kept).
 * GAUSS-SEIDEL (seidel=1): identical formula but uses the NEWEST available
 * values immediately (in-place sweep) - typically converges ~2x faster.
 * Both need a_ii != 0 and converge if A is strictly diagonally dominant.
 * reslog[k] records ||Ax-b|| after sweep k for the convergence plot.        */
static int jacobi_seidel(int n, const double *A, const double *b,
                          double *x, int seidel, double tol, int maxit,
                          double *reslog, int *iters, char *err, int errsize) {
    double x_old[MAX_N];
    for (int i = 0; i < n; i++)
        if (fabs(A[i * n + i]) < 1e-14) {
            snprintf(err, errsize, "zero diagonal a[%d][%d] - reorder rows",
                     i + 1, i + 1);
            return -1;
        }
    *iters = 0;
    for (int k = 0; k < maxit && k < MAX_ITERS; k++) {
        memcpy(x_old, x, (size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) {
            double s = b[i];
            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                /* Seidel reads x[] (already updated for j<i);
                 * Jacobi reads the frozen x_old[] snapshot.                 */
                s -= A[i * n + j] * (seidel ? x[j] : x_old[j]);
            }
            x[i] = s / A[i * n + i];
        }
        double res = residual_norm(n, A, b, x);
        reslog[(*iters)++] = res;
        if (!finite_d(res) || res > 1e12) {
            snprintf(err, errsize,
                     "diverged at sweep %d (matrix not diagonally dominant?)",
                     k + 1);
            return -1;
        }
        if (res < tol) return 0;
    }
    snprintf(err, errsize, "no convergence in %d sweeps (res=%.3g)",
             *iters, reslog[*iters - 1]);
    return 1;                     /* finished without reaching tol           */
}

/* =============================================================================
 * 6. EIGENVALUE SOLVER - POWER METHOD
 *
 * Repeatedly apply A to a vector: v <- A v / ||A v||. The component along
 * the DOMINANT eigenvector (largest |lambda|) grows fastest, so v turns
 * into that eigenvector; the eigenvalue is read off with the Rayleigh
 * quotient  lambda = (v' A v)/(v' v). Convergence rate |l2/l1|^k.
 * lamlog[k] records the estimate after iteration k for the plot.            */
static int power_method(int n, const double *A, double *v, double tol,
                         int maxit, double *lamlog, int *iters,
                         double *lambda_out, char *err, int errsize) {
    double w[MAX_N], lambda = 0.0, lambda_old = 0.0;

    /* normalize the start vector (reject zero) */
    double nrm = 0.0;
    for (int i = 0; i < n; i++) nrm += v[i] * v[i];
    nrm = sqrt(nrm);
    if (nrm < 1e-14) { snprintf(err, errsize, "start vector is zero"); return -1; }
    for (int i = 0; i < n; i++) v[i] /= nrm;

    *iters = 0;
    for (int k = 0; k < maxit && k < MAX_ITERS; k++) {
        for (int i = 0; i < n; i++) {                      /* w = A v        */
            double s = 0.0;
            for (int j = 0; j < n; j++) s += A[i * n + j] * v[j];
            w[i] = s;
        }
        double vw = 0.0, vv = 0.0;                         /* Rayleigh       */
        for (int i = 0; i < n; i++) { vw += v[i] * w[i]; vv += v[i] * v[i]; }
        lambda = vw / vv;

        nrm = 0.0;                                         /* normalize      */
        for (int i = 0; i < n; i++) nrm += w[i] * w[i];
        nrm = sqrt(nrm);
        if (nrm < 1e-14) {
            snprintf(err, errsize, "A*v vanished - eigenvalue 0 dominant?");
            return -1;
        }
        for (int i = 0; i < n; i++) v[i] = w[i] / nrm;

        lamlog[(*iters)++] = lambda;
        if (k > 0 && fabs(lambda - lambda_old) < tol) {
            *lambda_out = lambda;
            return 0;
        }
        lambda_old = lambda;
    }
    *lambda_out = lambda;
    snprintf(err, errsize, "no convergence in %d iterations", *iters);
    return 1;
}

/* =============================================================================
 * 7. INPUT PARSING HELPERS
 * ===========================================================================*/

/* Parse "[a,b;c,d]" into a row-major array (same syntax as ode_gui.c).      */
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

/* =============================================================================
 * 8. OUTPUT CALLBACKS - status text + plot painting
 * ===========================================================================*/

static void cb_status(const char *fmt, ...) {
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    SetWindowTextA(CTL(IDC_STATUS), buf);
}

/* append helper for building multi-line result reports                      */
static void sappend(char *dst, int size, const char *fmt, ...) {
    va_list ap;
    size_t len = strlen(dst);
    if (len + 1 >= (size_t)size) return;
    va_start(ap, fmt);
    vsnprintf(dst + len, (size_t)size - len, fmt, ap);
    va_end(ap);
}

/* draw one run's curves into the plot rectangle                             */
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
            if (px < ml - 2000 || px > ml + pw + 2000) { started = 0; continue; }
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

        /* legend entry: colored dash + "r<run> c<curve>"                    */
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

/* paint callback: frame, auto-scaled axes, zero lines, held + live runs     */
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

    /* ---- auto-scale over every finite point of every run ---- */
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
    /* 5% padding so markers at the extremes stay visible */
    double xm = 0.05 * (x1 - x0), ym = 0.05 * (y1 - y0);
    x0 -= xm; x1 += xm; y0 -= ym; y1 += ym;

    /* ---- axes box + tick labels ---- */
    HPEN axis = CreatePen(PS_SOLID, 1, RGB(0, 0, 0));
    HPEN olda = (HPEN)SelectObject(hdc, axis);
    MoveToEx(hdc, ml, mt, NULL);
    LineTo(hdc, ml, mt + ph);
    LineTo(hdc, ml + pw, mt + ph);
    SelectObject(hdc, olda);
    DeleteObject(axis);

    /* dashed zero lines when 0 is inside the range */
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

    /* axis captions come from the most recent run                           */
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
 * 9. BUTTON CALLBACKS
 * ===========================================================================*/

/* ---- keypad: insert text at the caret of the last-focused expression box  */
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
    if (PAD[key].insert) {                                 /* plain insert   */
        SendMessageA(target, EM_REPLACESEL, TRUE, (LPARAM)PAD[key].insert);
    } else if (!strcmp(PAD[key].label, "DEL")) {           /* backspace      */
        DWORD s = 0, e = 0;
        SendMessage(target, EM_GETSEL, (WPARAM)&s, (LPARAM)&e);
        if (s == e && s > 0) SendMessage(target, EM_SETSEL, s - 1, e);
        SendMessageA(target, EM_REPLACESEL, TRUE, (LPARAM)"");
    } else {                                               /* AC: clear box  */
        SetWindowTextA(target, "");
    }
}

static void cb_clear(void) {
    g_have_live = 0;
    g_held_count = 0;
    cb_status("plot cleared");
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* enable exactly the inputs the chosen problem uses                         */
static void update_enabled(int problem) {
    EnableWindow(CTL(IDC_EDIT_FX),   problem == PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_GX),   problem == PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_A),    problem == PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_B),    problem == PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_X0),   problem == PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_MATA), problem != PROB_ROOT);
    EnableWindow(CTL(IDC_EDIT_VECB), problem == PROB_LINEAR);
    EnableWindow(CTL(IDC_EDIT_XV0),  problem != PROB_ROOT);
}

/* repopulate the solver combo when the problem family changes               */
static void cb_problem_changed(void) {
    int problem = (int)SendMessage(CTL(IDC_COMBO_PROBLEM), CB_GETCURSEL, 0, 0);
    HWND combo = CTL(IDC_COMBO_SOLVER);
    SendMessage(combo, CB_RESETCONTENT, 0, 0);
    const char **names;
    int count;
    switch (problem) {
    case PROB_LINEAR: names = SOLVERS_LINEAR; count = 5; break;
    case PROB_EIGEN:  names = SOLVERS_EIGEN;  count = 1; break;
    default:          names = SOLVERS_ROOT;   count = 3; break;
    }
    for (int i = 0; i < count; i++)
        SendMessageA(combo, CB_ADDSTRING, 0, (LPARAM)names[i]);
    SendMessage(combo, CB_SETCURSEL, 0, 0);
    update_enabled(problem);
}

/* ---- SOLVE for the root-finding family -------------------------------- */
static void solve_root(int method, double tol, int maxit) {
    char text[MAX_LINE], err[256];
    Expr f, g;

    get_edit(IDC_EDIT_FX, text, sizeof(text));
    if (expr_compile(text, &f, err, sizeof(err)) != 0) {
        cb_status("f(x) error: %s", err);
        return;
    }
    if (method == RT_FIXEDPOINT) {
        get_edit(IDC_EDIT_GX, text, sizeof(text));
        if (expr_compile(text, &g, err, sizeof(err)) != 0) {
            cb_status("g(x) error: %s", err);
            return;
        }
    }
    double a = 0, b = 0, x0 = 0;
    if (method == RT_FALSEPOS) {
        if (get_edit_double(IDC_EDIT_A, &a) != 0
            || get_edit_double(IDC_EDIT_B, &b) != 0 || a >= b) {
            cb_status("error: need bracket a < b");
            return;
        }
    } else if (get_edit_double(IDC_EDIT_X0, &x0) != 0) {
        cb_status("error: initial guess x0 must be a number");
        return;
    }

    IterLog log;
    memset(&log, 0, sizeof(log));
    err[0] = '\0';
    int rc;
    switch (method) {
    case RT_FALSEPOS:
        rc = solve_false_position(&f, a, b, tol, maxit, &log, err, sizeof(err));
        break;
    case RT_NEWTON:
        rc = solve_newton(&f, x0, tol, maxit, &log, err, sizeof(err));
        break;
    default:
        rc = solve_fixed_point(&g, x0, tol, maxit, &log, err, sizeof(err));
        break;
    }
    if (rc != 0) { cb_status("solver error: %s", err); return; }

    /* plot: f(x) sampled over a window covering bracket/iterates + markers  */
    double lo, hi;
    if (method == RT_FALSEPOS) { lo = a; hi = b; }
    else {
        lo = hi = x0;
        for (int i = 0; i < log.n; i++) {
            if (finite_d(log.xk[i]) && log.xk[i] < lo) lo = log.xk[i];
            if (finite_d(log.xk[i]) && log.xk[i] > hi) hi = log.xk[i];
        }
        double span = (hi - lo < 1e-9) ? 1.0 : 0.3 * (hi - lo);
        lo -= span; hi += span;
    }
    memset(&g_live, 0, sizeof(g_live));
    snprintf(g_live.xlabel, sizeof(g_live.xlabel), "x");
    snprintf(g_live.ylabel, sizeof(g_live.ylabel), "f(x) + iterates");
    curve_add(&g_live, 0);                                 /* the f(x) curve */
    for (int i = 0; i < MAX_PTS - 1; i++) {
        double xx = lo + (hi - lo) * i / (MAX_PTS - 2);
        curve_push(&g_live, xx, expr_eval(&f, xx, 0, 0, 0));
    }
    curve_add(&g_live, 1);                                 /* iterate marks  */
    for (int i = 0; i < log.n; i++)
        curve_push(&g_live, log.xk[i], expr_eval(&f, log.xk[i], 0, 0, 0));
    g_have_live = 1;

    /* status report with a small iteration table                            */
    static char rep[4096];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "%s\r\n", log.converged
            ? "CONVERGED" : "iteration cap reached (best estimate shown)");
    sappend(rep, sizeof(rep), "root  x = %.12g\r\nf(root) = %.4g\r\n"
            "iterations = %d\r\n\r\n  k          x_k            %s\r\n",
            log.root, expr_eval(&f, log.root, 0, 0, 0), log.n,
            (method == RT_FIXEDPOINT) ? "step" : "f(x_k)");
    int show = (log.n > 25) ? 25 : log.n;
    for (int i = 0; i < show; i++)
        sappend(rep, sizeof(rep), "%3d  %15.10g  %12.4g\r\n",
                i + 1, log.xk[i], log.fk[i]);
    if (log.n > show) sappend(rep, sizeof(rep), "  ... %d more\r\n", log.n - show);
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* ---- SOLVE for the linear-system family -------------------------------- */
static void solve_linear(int method, double tol, int maxit) {
    char text[MAX_LINE], err[256];
    double A[MAX_N * MAX_N], bv[MAX_N], x[MAX_N], Ainv[MAX_N * MAX_N];
    int rows, cols, n;

    get_edit(IDC_EDIT_MATA, text, sizeof(text));
    if (parse_bracket_matrix(text, A, MAX_N * MAX_N, &rows, &cols) != 0
        || rows != cols || rows > MAX_N) {
        cb_status("error: A must be square up to %dx%d, e.g. [4,-1;-1,4]", MAX_N, MAX_N);
        return;
    }
    n = rows;
    get_edit(IDC_EDIT_VECB, text, sizeof(text));
    if (parse_bracket_matrix(text, bv, MAX_N, &rows, &cols) != 0
        || rows * cols != n) {
        cb_status("error: b needs exactly %d values, e.g. [1;2;...]", n);
        return;
    }

    memset(x, 0, sizeof(x));
    static char rep[8192];
    rep[0] = '\0';
    memset(&g_live, 0, sizeof(g_live));

    if (method == LN_JACOBI || method == LN_SEIDEL) {
        /* initial vector is optional - default all zeros                    */
        double tmp[MAX_N];
        get_edit(IDC_EDIT_XV0, text, sizeof(text));
        if (parse_bracket_matrix(text, tmp, MAX_N, &rows, &cols) == 0
            && rows * cols == n)
            memcpy(x, tmp, (size_t)n * sizeof(double));

        double reslog[MAX_ITERS];
        int iters = 0;
        int rc = jacobi_seidel(n, A, bv, x, method == LN_SEIDEL,
                                tol, maxit, reslog, &iters, err, sizeof(err));
        if (rc < 0) { cb_status("solver error: %s", err); return; }

        snprintf(g_live.xlabel, sizeof(g_live.xlabel), "sweep k");
        snprintf(g_live.ylabel, sizeof(g_live.ylabel), "log10 ||Ax-b||");
        curve_add(&g_live, 0);
        for (int i = 0; i < iters; i++)
            curve_push(&g_live, i + 1,
                       log10(reslog[i] > 1e-300 ? reslog[i] : 1e-300));
        g_have_live = 1;

        sappend(rep, sizeof(rep), "%s: %s after %d sweeps\r\n\r\n",
                (method == LN_SEIDEL) ? "Gauss-Seidel" : "Gauss-Jacobi",
                (rc == 0) ? "CONVERGED" : err, iters);
    } else {
        int rc;
        if (method == LN_INVERSE) {
            rc = gj_inverse(n, A, Ainv);
            if (rc == 0) {
                for (int i = 0; i < n; i++) {              /* x = A^-1 b     */
                    double s = 0.0;
                    for (int j = 0; j < n; j++) s += Ainv[i * n + j] * bv[j];
                    x[i] = s;
                }
                sappend(rep, sizeof(rep), "Inverse of A (by Gauss-Jordan):\r\n");
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++)
                        sappend(rep, sizeof(rep), " %11.5g", Ainv[i * n + j]);
                    sappend(rep, sizeof(rep), "\r\n");
                }
                sappend(rep, sizeof(rep), "\r\n");
            }
        } else if (method == LN_JORDAN) {
            rc = gauss_jordan(n, A, bv, x);
        } else {
            rc = gauss_elimination(n, A, bv, x);
        }
        if (rc != 0) { cb_status("error: matrix is singular (pivot ~ 0)"); return; }

        /* plot solution components as markers                               */
        snprintf(g_live.xlabel, sizeof(g_live.xlabel), "index i");
        snprintf(g_live.ylabel, sizeof(g_live.ylabel), "x_i");
        curve_add(&g_live, 1);
        for (int i = 0; i < n; i++) curve_push(&g_live, i + 1, x[i]);
        g_have_live = 1;
    }

    sappend(rep, sizeof(rep), "solution x:\r\n");
    for (int i = 0; i < n; i++)
        sappend(rep, sizeof(rep), "  x%d = %.12g\r\n", i + 1, x[i]);
    sappend(rep, sizeof(rep), "\r\nresidual ||Ax-b|| = %.4g",
            residual_norm(n, A, bv, x));
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* ---- SOLVE for the eigenvalue family ------------------------------------ */
static void solve_eigen(double tol, int maxit) {
    char text[MAX_LINE], err[256];
    double A[MAX_N * MAX_N], v[MAX_N];
    int rows, cols, n;

    get_edit(IDC_EDIT_MATA, text, sizeof(text));
    if (parse_bracket_matrix(text, A, MAX_N * MAX_N, &rows, &cols) != 0
        || rows != cols || rows > MAX_N) {
        cb_status("error: A must be square up to %dx%d", MAX_N, MAX_N);
        return;
    }
    n = rows;

    for (int i = 0; i < n; i++) v[i] = 1.0;                /* default start  */
    double tmp[MAX_N];
    get_edit(IDC_EDIT_XV0, text, sizeof(text));
    if (parse_bracket_matrix(text, tmp, MAX_N, &rows, &cols) == 0
        && rows * cols == n)
        memcpy(v, tmp, (size_t)n * sizeof(double));

    double lamlog[MAX_ITERS], lambda = 0.0;
    int iters = 0;
    err[0] = '\0';
    int rc = power_method(n, A, v, tol, maxit, lamlog, &iters,
                           &lambda, err, sizeof(err));
    if (rc < 0) { cb_status("solver error: %s", err); return; }

    memset(&g_live, 0, sizeof(g_live));
    snprintf(g_live.xlabel, sizeof(g_live.xlabel), "iteration k");
    snprintf(g_live.ylabel, sizeof(g_live.ylabel), "lambda estimate");
    curve_add(&g_live, 0);
    for (int i = 0; i < iters; i++) curve_push(&g_live, i + 1, lamlog[i]);
    g_have_live = 1;

    static char rep[4096];
    rep[0] = '\0';
    sappend(rep, sizeof(rep), "Power method: %s (%d iterations)\r\n\r\n"
            "dominant eigenvalue  lambda = %.12g\r\n\r\n"
            "eigenvector (2-norm = 1):\r\n",
            (rc == 0) ? "CONVERGED" : err, iters, lambda);
    for (int i = 0; i < n; i++)
        sappend(rep, sizeof(rep), "  v%d = %.10g\r\n", i + 1, v[i]);
    cb_status("%s", rep);
    InvalidateRect(g_hwnd, NULL, FALSE);
}

/* THE solve button: read common settings, HOLD bookkeeping, dispatch        */
static void cb_solve(void) {
    int problem = (int)SendMessage(CTL(IDC_COMBO_PROBLEM), CB_GETCURSEL, 0, 0);
    int method  = (int)SendMessage(CTL(IDC_COMBO_SOLVER), CB_GETCURSEL, 0, 0);
    if (method < 0) { cb_status("error: pick a solver"); return; }

    double tol;
    int maxit;
    if (get_edit_double(IDC_EDIT_TOL, &tol) != 0 || tol <= 0) tol = 1e-8;
    if (get_edit_int(IDC_EDIT_MAXIT, &maxit) != 0 || maxit < 1) maxit = 100;

    /* HOLD: keep the current curves as an overlay for comparison            */
    if (SendMessage(CTL(IDC_CHECK_HOLD), BM_GETCHECK, 0, 0) == BST_CHECKED)
        hold_live_run();
    else
        g_have_live = 0;

    switch (problem) {
    case PROB_LINEAR: solve_linear(method, tol, maxit); break;
    case PROB_EIGEN:  solve_eigen(tol, maxit); break;
    default:          solve_root(method, tol, maxit); break;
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
        /* remember which EXPRESSION box has the caret for the keypad        */
        if (code == EN_SETFOCUS && (id == IDC_EDIT_FX || id == IDC_EDIT_GX))
            g_expr_target = (HWND)lp;
        if (id >= IDC_PAD_BASE && id < IDC_PAD_BASE + NPAD && code == BN_CLICKED) {
            cb_pad(id - IDC_PAD_BASE);
            return 0;
        }
        switch (id) {
        case IDC_BTN_SOLVE: cb_solve(); return 0;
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
        HDC mem = CreateCompatibleDC(hdc);                 /* double buffer */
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

    /* problem + solver drop-downs */
    mk_ctl("STATIC", "problem", SS_RIGHT, lx, y + 4, lw, 18, 0);
    HWND cp = mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
                      ex, y, ew, 120, IDC_COMBO_PROBLEM);
    SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)"Equation f(x) = 0 (algebraic / transcendental)");
    SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)"Linear system A x = b");
    SendMessageA(cp, CB_ADDSTRING, 0, (LPARAM)"Eigenvalue problem A v = lambda v");
    SendMessage(cp, CB_SETCURSEL, 0, 0);
    y += rh;
    mk_ctl("STATIC", "solver", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("COMBOBOX", "", CBS_DROPDOWNLIST | WS_VSCROLL,
           ex, y, ew, 160, IDC_COMBO_SOLVER);
    y += rh + 2;

    /* root-finding inputs */
    mk_ctl("STATIC", "f(x) =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "x^3 - x - 2", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_FX);
    y += rh;
    mk_ctl("STATIC", "g(x) =", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "(x + 2)^(1/3)", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_GX);
    y += rh;
    mk_ctl("STATIC", "a  b  x0", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1", WS_BORDER | ES_AUTOHSCROLL, ex, y, 124, 22, IDC_EDIT_A);
    mk_ctl("EDIT", "2", WS_BORDER | ES_AUTOHSCROLL, ex + 136, y, 124, 22, IDC_EDIT_B);
    mk_ctl("EDIT", "1.5", WS_BORDER | ES_AUTOHSCROLL, ex + 272, y, 124, 22, IDC_EDIT_X0);
    y += rh + 2;

    /* linear-system / eigen inputs */
    mk_ctl("STATIC", "A", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "[4,-1,0; -1,4,-1; 0,-1,4]", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_MATA);
    y += rh;
    mk_ctl("STATIC", "b", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "[2; 4; 10]", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_VECB);
    y += rh;
    mk_ctl("STATIC", "x start", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "[0; 0; 0]", WS_BORDER | ES_AUTOHSCROLL,
           ex, y, ew, 22, IDC_EDIT_XV0);
    y += rh + 2;

    /* solver settings */
    mk_ctl("STATIC", "tol", SS_RIGHT, lx, y + 4, lw, 18, 0);
    mk_ctl("EDIT", "1e-8", WS_BORDER | ES_AUTOHSCROLL, ex, y, 124, 22, IDC_EDIT_TOL);
    mk_ctl("STATIC", "max iter", SS_RIGHT, ex + 136, y + 4, 60, 18, 0);
    mk_ctl("EDIT", "100", WS_BORDER | ES_AUTOHSCROLL, ex + 204, y, 124, 22, IDC_EDIT_MAXIT);
    y += rh + 2;

    /* hold + action buttons */
    mk_ctl("BUTTON", "Hold previous result (overlay)", BS_AUTOCHECKBOX,
           ex, y, 240, 22, IDC_CHECK_HOLD);
    mk_ctl("BUTTON", "SOLVE", BS_PUSHBUTTON, ex + 250, y - 2, 70, 26, IDC_BTN_SOLVE);
    mk_ctl("BUTTON", "CLEAR", BS_PUSHBUTTON, ex + 326, y - 2, 70, 26, IDC_BTN_CLEAR);
    y += rh + 6;

    /* calculator keypad: 8 columns of small buttons that type into the
     * expression box that last had the caret (f(x) or g(x))                 */
    mk_ctl("STATIC", "keypad - types into f(x) / g(x):", SS_LEFT,
           lx, y, 300, 16, 0);
    y += 18;
    for (int i = 0; i < NPAD; i++) {
        int col = i % 8, row = i / 8;
        mk_ctl("BUTTON", PAD[i].label, BS_PUSHBUTTON,
               lx + col * 60, y + row * 27, 56, 24, IDC_PAD_BASE + i);
    }
    y += (NPAD / 8) * 27 + 8;

    /* status / results area */
    mk_ctl("EDIT", "pick a problem + solver, enter data, press SOLVE",
           WS_BORDER | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL | WS_VSCROLL,
           lx, y, PANEL_W - 25, 250, IDC_STATUS);

    cb_problem_changed();         /* fill the solver combo for problem 0     */
}

int main(void) {
    WNDCLASSA wc = {0};
    wc.lpfnWndProc = main_wnd_proc;
    wc.hInstance = GetModuleHandle(NULL);
    wc.lpszClassName = "EqGuiMainWindow";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    RegisterClassA(&wc);

    g_hwnd = CreateWindowExA(0, wc.lpszClassName,
                              "Equations & Eigenvalue Problems Lab",
                              WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                              CW_USEDEFAULT, CW_USEDEFAULT, 1250, 800,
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
