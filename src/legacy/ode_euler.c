#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <windows.h>

#define MAX_N 10   /* max number of states  */
#define MAX_M 5    /* max number of inputs  */
#define MAX_P 5    /* max number of outputs */

typedef struct {
    int n, m, p;             /* actual dimensions in use            */
    double A[MAX_N * MAX_N]; /* n x n, row-major: A[i*n+j]          */
    double B[MAX_N * MAX_M]; /* n x m, row-major: B[i*m+j]          */
    double C[MAX_P * MAX_N]; /* p x n, row-major: C[i*n+j]          */
    double D[MAX_P * MAX_M]; /* p x m, row-major: D[i*m+j]          */
} StateSpaceSystem;

typedef void (*ode_func_t)(const StateSpaceSystem *sys, const double *x,
                            const double *u, double *x_dot);

typedef void (*newton_func_t)(ode_func_t ode, const StateSpaceSystem *sys,
                               const double *x_n, const double *u, double dt,
                               double *x_guess, double tol, int max_iter);

void redraw_gui(const double *time_log, const double *y_log, int num_samples, int p);

/* ---------- system: x_dot = A*x + B*u ---------- */
void ode_state_space(const StateSpaceSystem *sys, const double *x,
                      const double *u, double *x_dot) {
    for (int i = 0; i < sys->n; i++) {
        double sum = 0.0;
        for (int j = 0; j < sys->n; j++) sum += sys->A[i * sys->n + j] * x[j];
        for (int j = 0; j < sys->m; j++) sum += sys->B[i * sys->m + j] * u[j];
        x_dot[i] = sum;
    }
}

/* ---------- output: y = C*x + D*u ---------- */
void compute_output(const StateSpaceSystem *sys, const double *x,
                     const double *u, double *y) {
    for (int i = 0; i < sys->p; i++) {
        double sum = 0.0;
        for (int j = 0; j < sys->n; j++) sum += sys->C[i * sys->n + j] * x[j];
        for (int j = 0; j < sys->m; j++) sum += sys->D[i * sys->m + j] * u[j];
        y[i] = sum;
    }
}

/* solves J*dx = rhs (n x n, row-major) via Gaussian elimination w/ partial pivoting */
int solve_linear_system(const double *J, const double *rhs, int n, double *dx) {
    double a[MAX_N][MAX_N + 1];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) a[i][j] = J[i * n + j];
        a[i][n] = rhs[i];
    }

    for (int k = 0; k < n; k++) {
        int piv = k;
        double best = fabs(a[k][k]);
        for (int i = k + 1; i < n; i++) {
            if (fabs(a[i][k]) > best) { best = fabs(a[i][k]); piv = i; }
        }
        if (best < 1e-14) return -1; /* singular Jacobian */
        if (piv != k) {
            for (int j = 0; j <= n; j++) {
                double tmp = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = tmp;
            }
        }
        for (int i = k + 1; i < n; i++) {
            double f = a[i][k] / a[k][k];
            for (int j = k; j <= n; j++) a[i][j] -= f * a[k][j];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        double sum = a[i][n];
        for (int j = i + 1; j < n; j++) sum -= a[i][j] * dx[j];
        dx[i] = sum / a[i][i];
    }
    return 0;
}

/* solves g(x_new) = x_new - x_n - dt*ode(x_new,u) = 0 for x_new, in place in x_guess */
void newton_raphson(ode_func_t ode, const StateSpaceSystem *sys,
                     const double *x_n, const double *u, double dt,
                     double *x_guess, double tol, int max_iter) {
    int n = sys->n;
    double h = 1e-6;
    double x[MAX_N], g[MAX_N], neg_g[MAX_N], f0[MAX_N], fp[MAX_N];
    double J[MAX_N * MAX_N], dx[MAX_N];

    for (int i = 0; i < n; i++) x[i] = x_guess[i];

    for (int iter = 0; iter < max_iter; iter++) {
        ode(sys, x, u, f0);
        for (int i = 0; i < n; i++) g[i] = x[i] - x_n[i] - dt * f0[i];

        for (int k = 0; k < n; k++) {
            double saved = x[k];
            x[k] = saved + h;
            ode(sys, x, u, fp);
            x[k] = saved;
            for (int i = 0; i < n; i++) {
                double identity = (i == k) ? 1.0 : 0.0;
                J[i * n + k] = identity - dt * (fp[i] - f0[i]) / h;
            }
        }

        for (int i = 0; i < n; i++) neg_g[i] = -g[i];
        if (solve_linear_system(J, neg_g, n, dx) != 0) break; /* singular, bail out */

        double step_norm = 0.0;
        for (int i = 0; i < n; i++) {
            x[i] += dx[i];
            step_norm += dx[i] * dx[i];
        }
        if (sqrt(step_norm) < tol) break;
    }

    for (int i = 0; i < n; i++) x_guess[i] = x[i];
}

void euler_solver(ode_func_t ode, const StateSpaceSystem *sys,
                   const double *x0, const double *u, double sim_time, double dt,
                   double *time_log, double *x_log, double *y_log, int *num_samples) {
    int n = sys->n, p = sys->p;
    double x[MAX_N], y[MAX_P], x_dot[MAX_N];
    for (int j = 0; j < n; j++) x[j] = x0[j];

    int steps = (int)(sim_time / dt);
    int redraw_every = steps / 100;
    if (redraw_every < 1) redraw_every = 1;

    for (int i = 0; i <= steps; i++) {
        time_log[i] = i * dt;
        for (int j = 0; j < n; j++) x_log[i * n + j] = x[j];
        compute_output(sys, x, u, y);
        for (int j = 0; j < p; j++) y_log[i * p + j] = y[j];

        if (i % redraw_every == 0 || i == steps) {
            redraw_gui(time_log, y_log, i + 1, p);
            Sleep(15);
        }

        ode(sys, x, u, x_dot);
        for (int j = 0; j < n; j++) x[j] = x[j] + dt * x_dot[j];
    }
    *num_samples = steps + 1;
}

void backward_euler_solver(newton_func_t newton, ode_func_t ode, const StateSpaceSystem *sys,
                            const double *x0, const double *u, double sim_time, double dt,
                            double tol, int max_iter,
                            double *time_log, double *x_log, double *y_log, int *num_samples) {
    int n = sys->n, p = sys->p;
    double x[MAX_N], y[MAX_P], x_guess[MAX_N];
    for (int j = 0; j < n; j++) x[j] = x0[j];

    int steps = (int)(sim_time / dt);
    int redraw_every = steps / 100;
    if (redraw_every < 1) redraw_every = 1;

    for (int i = 0; i <= steps; i++) {
        time_log[i] = i * dt;
        for (int j = 0; j < n; j++) x_log[i * n + j] = x[j];
        compute_output(sys, x, u, y);
        for (int j = 0; j < p; j++) y_log[i * p + j] = y[j];

        if (i % redraw_every == 0 || i == steps) {
            redraw_gui(time_log, y_log, i + 1, p);
            Sleep(15);
        }

        for (int j = 0; j < n; j++) x_guess[j] = x[j]; /* initial guess = current state */
        newton(ode, sys, x, u, dt, x_guess, tol, max_iter);
        for (int j = 0; j < n; j++) x[j] = x_guess[j];
    }
    *num_samples = steps + 1;
}

/* ---------- console input helpers ---------- */
static void flush_stdin_line(void) {
    int ch;
    while ((ch = getchar()) != '\n' && ch != EOF) { }
}

int read_int(const char *prompt) {
    int val;
    for (;;) {
        printf("%s", prompt);
        if (scanf("%d", &val) == 1) return val;
        printf("  invalid integer, try again.\n");
        flush_stdin_line();
    }
}

int read_int_bounded(const char *prompt, int min, int max) {
    for (;;) {
        int val = read_int(prompt);
        if (val >= min && val <= max) return val;
        printf("  value must be between %d and %d.\n", min, max);
    }
}

double read_double(const char *prompt) {
    double val;
    for (;;) {
        printf("%s", prompt);
        if (scanf("%lf", &val) == 1) return val;
        printf("  invalid number, try again.\n");
        flush_stdin_line();
    }
}

void read_matrix(const char *name, double *mat, int rows, int cols) {
    char prompt[64];
    printf("Enter matrix %s (%d x %d):\n", name, rows, cols);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            snprintf(prompt, sizeof(prompt), "  %s[%d][%d] = ", name, i + 1, j + 1);
            mat[i * cols + j] = read_double(prompt);
        }
    }
}

void read_vector(const char *name, double *vec, int len) {
    char prompt[64];
    printf("Enter vector %s (length %d):\n", name, len);
    for (int i = 0; i < len; i++) {
        snprintf(prompt, sizeof(prompt), "  %s[%d] = ", name, i + 1);
        vec[i] = read_double(prompt);
    }
}

/* ---------- GUI plot window (Win32 GDI) ---------- */
static const double *g_time_log = NULL;
static const double *g_y_log = NULL;
static int g_num_samples = 0;
static int g_p = 0;
static double g_sim_time = 1.0;
static volatile int g_window_closed = 0;
static HWND g_hwnd = NULL;

static const COLORREF PLOT_PALETTE[] = {
    RGB(200, 0, 0), RGB(0, 110, 200), RGB(0, 150, 0), RGB(200, 120, 0), RGB(150, 0, 150)
};
#define PLOT_PALETTE_N (sizeof(PLOT_PALETTE) / sizeof(PLOT_PALETTE[0]))

static void draw_plot(HDC hdc, int w, int h) {
    int margin_left = 70, margin_right = 100, margin_top = 20, margin_bottom = 30;
    int plot_w = w - margin_left - margin_right;
    int plot_h = h - margin_top - margin_bottom;
    if (plot_w <= 0 || plot_h <= 0 || g_num_samples < 2) return;

    double y_min = g_y_log[0], y_max = g_y_log[0];
    for (int s = 0; s < g_num_samples; s++) {
        for (int i = 0; i < g_p; i++) {
            double v = g_y_log[s * g_p + i];
            if (v < y_min) y_min = v;
            if (v > y_max) y_max = v;
        }
    }
    if (fabs(y_max - y_min) < 1e-12) { y_max += 1.0; y_min -= 1.0; }

    double t0 = 0.0, t1 = g_sim_time;

    HPEN axis_pen = CreatePen(PS_SOLID, 1, RGB(0, 0, 0));
    HPEN old_pen = (HPEN)SelectObject(hdc, axis_pen);
    MoveToEx(hdc, margin_left, margin_top, NULL);
    LineTo(hdc, margin_left, margin_top + plot_h);
    LineTo(hdc, margin_left + plot_w, margin_top + plot_h);
    SelectObject(hdc, old_pen);
    DeleteObject(axis_pen);

    char buf[64];
    SetBkMode(hdc, TRANSPARENT);
    snprintf(buf, sizeof(buf), "%.4g", y_max);
    TextOutA(hdc, 2, margin_top - 6, buf, (int)strlen(buf));
    snprintf(buf, sizeof(buf), "%.4g", y_min);
    TextOutA(hdc, 2, margin_top + plot_h - 8, buf, (int)strlen(buf));
    TextOutA(hdc, margin_left - 4, margin_top + plot_h + 6, "0", 1);
    snprintf(buf, sizeof(buf), "%.4g s", t1);
    TextOutA(hdc, margin_left + plot_w - 40, margin_top + plot_h + 6, buf, (int)strlen(buf));

    for (int i = 0; i < g_p; i++) {
        COLORREF color = PLOT_PALETTE[i % PLOT_PALETTE_N];
        HPEN pen = CreatePen(PS_SOLID, 2, color);
        HPEN prev = (HPEN)SelectObject(hdc, pen);

        for (int s = 0; s < g_num_samples; s++) {
            double t = g_time_log[s];
            double y = g_y_log[s * g_p + i];
            int x_px = margin_left + (int)((t - t0) / (t1 - t0) * plot_w);
            int y_px = margin_top + (int)((y_max - y) / (y_max - y_min) * plot_h);
            if (s == 0) MoveToEx(hdc, x_px, y_px, NULL);
            else LineTo(hdc, x_px, y_px);
        }
        SelectObject(hdc, prev);
        DeleteObject(pen);

        int ly = margin_top + i * 18;
        HPEN lpen = CreatePen(PS_SOLID, 3, color);
        HPEN lprev = (HPEN)SelectObject(hdc, lpen);
        MoveToEx(hdc, w - margin_right + 10, ly + 6, NULL);
        LineTo(hdc, w - margin_right + 30, ly + 6);
        SelectObject(hdc, lprev);
        DeleteObject(lpen);

        snprintf(buf, sizeof(buf), "y%d", i + 1);
        TextOutA(hdc, w - margin_right + 34, ly, buf, (int)strlen(buf));
    }
}

static LRESULT CALLBACK plot_wnd_proc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
    switch (msg) {
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC hdc = BeginPaint(hwnd, &ps);
        RECT rc; GetClientRect(hwnd, &rc);
        int w = rc.right - rc.left, h = rc.bottom - rc.top;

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
                              WS_OVERLAPPEDWINDOW, CW_USEDEFAULT, CW_USEDEFAULT,
                              900, 600, NULL, NULL, wc.hInstance, NULL);
    ShowWindow(g_hwnd, SW_SHOW);
    UpdateWindow(g_hwnd);
}

static void pump_messages_nonblocking(void) {
    MSG msg;
    while (PeekMessage(&msg, NULL, 0, 0, PM_REMOVE)) {
        if (msg.message == WM_QUIT) { g_window_closed = 1; return; }
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }
}

void redraw_gui(const double *time_log, const double *y_log, int num_samples, int p) {
    if (g_window_closed) return;
    g_time_log = time_log;
    g_y_log = y_log;
    g_num_samples = num_samples;
    g_p = p;
    InvalidateRect(g_hwnd, NULL, FALSE);
    UpdateWindow(g_hwnd);
    pump_messages_nonblocking();
}

int main(void) {
    StateSpaceSystem sys;

    printf("=== State-space system definition (x_dot = A*x + B*u, y = C*x + D*u) ===\n");
    sys.n = read_int_bounded("Number of states n (1-10): ", 1, MAX_N);
    sys.m = read_int_bounded("Number of inputs m (1-5): ", 1, MAX_M);
    sys.p = read_int_bounded("Number of outputs p (1-5): ", 1, MAX_P);

    read_matrix("A", sys.A, sys.n, sys.n);
    read_matrix("B", sys.B, sys.n, sys.m);
    read_matrix("C", sys.C, sys.p, sys.n);
    read_matrix("D", sys.D, sys.p, sys.m);

    double x0[MAX_N], u[MAX_M];
    read_vector("x0", x0, sys.n);
    read_vector("u (held constant over the simulation)", u, sys.m);

    printf("\n=== Solver selection ===\n");
    printf("  1) Forward Euler\n");
    printf("  2) Backward Euler (Newton-Raphson)\n");
    int solver_choice = read_int_bounded("Solver choice: ", 1, 2);

    double sim_time = read_double("Simulation time [s]: ");
    double dt = read_double("Step time dt [s]: ");

    double tol = 1e-8;
    int max_iter = 50;
    if (solver_choice == 2) {
        tol = read_double("Newton-Raphson tolerance: ");
        max_iter = read_int_bounded("Newton-Raphson max iterations: ", 1, 1000);
    }

    int num_samples = (int)(sim_time / dt) + 1;
    double *time_log = malloc((size_t)num_samples * sizeof(double));
    double *x_log = malloc((size_t)num_samples * sys.n * sizeof(double));
    double *y_log = malloc((size_t)num_samples * sys.p * sizeof(double));

    ode_func_t ode = ode_state_space;

    create_plot_window(sim_time);

    if (solver_choice == 1) {
        euler_solver(ode, &sys, x0, u, sim_time, dt, time_log, x_log, y_log, &num_samples);
    } else {
        backward_euler_solver(newton_raphson, ode, &sys, x0, u, sim_time, dt,
                               tol, max_iter, time_log, x_log, y_log, &num_samples);
    }

    printf("\nSimulation complete. Close the plot window to exit.\n");
    MSG msg;
    while (!g_window_closed && GetMessage(&msg, NULL, 0, 0)) {
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }

    free(time_log);
    free(x_log);
    free(y_log);
    return 0;
}
