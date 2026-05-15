#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

static constexpr double gamma_gas = 5.0 / 3.0;
static constexpr double c_Srazdel = 4.0;
static constexpr double nu = 0.5;
static constexpr double pi = 3.141592653589793238462643383279502884;
static constexpr double k = 0.75;

double initial_rho_gas(double /*s*/) {
    return 1.0;
}

double initial_p_gas(double /*s*/) {
    return 1.0;
}

double initial_energy_gas(double s) {
    return initial_p_gas(s) / ((gamma_gas - 1.0) * initial_rho_gas(s));
}

double initial_v_gas(double /*s*/) {
    return 0.0;
}

double initial_r_gas(double s) {
    return cbrt(max(0.0, 3.0 * s / initial_rho_gas(s)));
}

double initial_rho_liq(double /*s*/) {
    return 10.0;
}

double initial_p_liq(double /*s*/) {
    return 1.0;
}

double initial_energy_liq(double /*s*/) {
    return 1.5;
}

double initial_v_liq(double /*s*/) {
    return 0.0;
}

double initial_r_liq(double s) {
    const double r0 = initial_r_gas(c_Srazdel);
    return cbrt(max(0.0, 3.0 * (s - c_Srazdel) / initial_rho_liq(s) + r0 * r0 * r0));
}

double v_left(double /*t*/) {
    return 0.0;
}

void Print(const vector<double>& list) {
    for (double el : list) {
        cout << el << ' ';
    }
    cout << '\n';
}

void writeTableToFile(const vector<vector<double>>& data,
                      const string& filename,
                      char delimiter = ' ',
                      int precision = 10) {
    ofstream out(filename);
    if (!out.is_open()) {
        throw runtime_error("cannot open file for writing: " + filename);
    }

    for (const auto& row : data) {
        for (size_t i = 0; i < row.size(); ++i) {
            out << fixed << setprecision(precision) << row[i];
            if (i + 1 != row.size()) {
                out << delimiter;
            }
        }
        out << '\n';
    }
}

int SearchIndexRazdela(const vector<double>& grids, double Srazdela) {
    for (size_t i = 0; i < grids.size(); ++i) {
        if (fabs(grids[i] - Srazdela) < 1e-8) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

vector<double> GenerateGrid(double start, double end, int n) {
    if (n < 2) {
        throw runtime_error("grid must contain at least two points");
    }

    vector<double> grid(static_cast<size_t>(n));
    const double h = (end - start) / static_cast<double>(n - 1);
    for (int i = 0; i < n; ++i) {
        grid[static_cast<size_t>(i)] = start + static_cast<double>(i) * h;
    }
    return grid;
}

namespace hydro_fixed {

struct State {
    vector<double> rho;    // cells: 0..N-1
    vector<double> p;      // cells: 0..N-1
    vector<double> energy; // cells: 0..N-1
    vector<double> w;      // cells: 0..N-1
    vector<double> g;      // p + w, cells: 0..N-1
    vector<double> v;      // nodes: 0..N
    vector<double> r;      // nodes: 0..N
};

struct StepResult {
    bool ok = false;
    bool converged = false;
    int iterations = 0;
    double defect = numeric_limits<double>::infinity();
    string message;
};

static double sqr(double x) {
    return x * x;
}

static double cube(double x) {
    return x * x * x;
}

static double Rgeom(double r_new, double r_old) {
    return (r_new * r_new + r_new * r_old + r_old * r_old) / 3.0;
}

static double getParam(const unordered_map<string, double>& params,
                       const string& name,
                       double fallback) {
    auto it = params.find(name);
    return it == params.end() ? fallback : it->second;
}

static bool isFiniteVector(const vector<double>& values) {
    for (double x : values) {
        if (!isfinite(x)) {
            return false;
        }
    }
    return true;
}

class HydroSolver {
public:
    HydroSolver(const unordered_map<string, double>& params,
                unordered_map<string, function<double(double)>> fun_gas,
                unordered_map<string, function<double(double)>> fun_liq,
                function<double(double)> v_left_function)
        : params_(params),
          fun_gas_(std::move(fun_gas)),
          fun_liq_(std::move(fun_liq)),
          v_left_(std::move(v_left_function)) {
        readConfig();
        initializeState();
    }

    void runImplicitSigmaPositive() {
        if (!(sigma_ > 0.0 && sigma_ <= 1.0)) {
            throw runtime_error("HydroGuGalanin implements formulas (14)-(16), so sigma must be in (0, 1]");
        }

        saveHistory();
        ofstream csv("solution.csv");
        if (!csv) {
            throw runtime_error("cannot open solution.csv");
        }
        writeCsvHeader(csv);
        writeCsv(csv, 0.0);

        int max_iter_used = 0;
        for (int j = 1; j < cnt_t_; ++j) {
            State next;
            StepResult res = tryImplicitStep(tau_, gridt_[static_cast<size_t>(j)], next);
            if (!res.ok || !res.converged) {
                ostringstream os;
                os << "iteration process did not converge at time step " << j
                   << ", t=" << setprecision(17) << gridt_[static_cast<size_t>(j)]
                   << ", iter=" << res.iterations
                   << ", defect=" << res.defect
                   << ", message=" << res.message;
                throw runtime_error(os.str());
            }

            state_ = std::move(next);
            max_iter_used = max(max_iter_used, res.iterations);
            saveHistory();
            writeCsv(csv, gridt_[static_cast<size_t>(j)]);

            if (debug_ || j % 20 == 0 || j == cnt_t_ - 1) {
                cout << "step=" << setw(4) << j
                     << " t=" << scientific << setprecision(6) << gridt_[static_cast<size_t>(j)]
                     << " iter=" << res.iterations
                     << " defect=" << res.defect
                     << " R_interface=" << state_.r[static_cast<size_t>(I_)]
                     << '\n';
            }
        }

        writeHistoryFiles();
        cout << "Finished: accepted=" << (cnt_t_ - 1)
             << ", rejected=0"
             << ", max_iter=" << max_iter_used
             << ", output=solution.csv, rho.txt, pressure.txt, energy.txt, velocity.txt, r.txt\n";
    }

    void runSigmaZeroExplicit() {
        if (fabs(sigma_) > 1e-14) {
            throw runtime_error("HydroGuGalaninSigmazero expects sigma = 0");
        }

        saveHistory();
        ofstream csv("solution_sigma0.csv");
        if (!csv) {
            throw runtime_error("cannot open solution_sigma0.csv");
        }
        writeCsvHeader(csv);
        writeCsv(csv, 0.0);

        for (int j = 1; j < cnt_t_; ++j) {
            State next;
            StepResult res = computeSigmaZeroStep(tau_, gridt_[static_cast<size_t>(j)], next);
            if (!res.ok) {
                ostringstream os;
                os << "sigma=0 step failed at time step " << j << ": " << res.message;
                throw runtime_error(os.str());
            }
            state_ = std::move(next);
            saveHistory();
            writeCsv(csv, gridt_[static_cast<size_t>(j)]);
        }

        writeHistoryFiles();
        cout << "Finished sigma=0: accepted=" << (cnt_t_ - 1)
             << ", output=solution_sigma0.csv, rho.txt, pressure.txt, energy.txt, velocity.txt, r.txt\n";
    }

private:
    unordered_map<string, double> params_;
    unordered_map<string, function<double(double)>> fun_gas_;
    unordered_map<string, function<double(double)>> fun_liq_;
    function<double(double)> v_left_;

    int cnt_s_ = 0;
    int cnt_t_ = 0;
    int N_ = 0;
    int I_ = 0;
    int max_iter_ = 100;
    double Smax_ = 0.0;
    double Tmax_ = 0.0;
    double h_ = 0.0;
    double tau_ = 0.0;
    double sigma_ = 0.5;
    double eps1_ = 1e-5;
    double eps2_ = 1e-12;
    double relaxation_ = 0.5;
    double viscosity_type_ = 1.0;
    double gutype_ = 1.0;
    bool history_enabled_ = true;
    bool debug_ = false;

    vector<double> grids_;
    vector<double> gridt_;
    State state_;
    vector<vector<double>> rho_history_;
    vector<vector<double>> p_history_;
    vector<vector<double>> energy_history_;
    vector<vector<double>> v_history_;
    vector<vector<double>> r_history_;

    function<double(double)> gasFunction(const string& name) const {
        auto it = fun_gas_.find(name);
        if (it == fun_gas_.end()) {
            throw runtime_error("missing gas function: " + name);
        }
        return it->second;
    }

    function<double(double)> liqFunction(const string& name) const {
        auto it = fun_liq_.find(name);
        if (it == fun_liq_.end()) {
            throw runtime_error("missing liquid function: " + name);
        }
        return it->second;
    }

    void readConfig() {
        cnt_s_ = static_cast<int>(llround(getParam(params_, "cnt_s", 9.0)));
        cnt_t_ = static_cast<int>(llround(getParam(params_, "cnt_t", 301.0)));
        Smax_ = getParam(params_, "Smax", 8.0);
        Tmax_ = getParam(params_, "Tmax", 6.0);
        sigma_ = getParam(params_, "sigma", 0.5);
        eps1_ = getParam(params_, "eps1", 1e-5);
        eps2_ = getParam(params_, "eps2", 1e-12);
        viscosity_type_ = getParam(params_, "viscosity", 1.0);
        gutype_ = getParam(params_, "Gutype", 1.0);
        history_enabled_ = (getParam(params_, "History", 1.0) != 0.0);
        debug_ = (getParam(params_, "debug", 0.0) != 0.0);
        relaxation_ = getParam(params_, "relaxation", 0.5);
        max_iter_ = static_cast<int>(llround(getParam(params_, "max_iter", 100.0)));

        if (cnt_s_ < 5) {
            throw runtime_error("cnt_s must be at least 5");
        }
        if (cnt_t_ < 2) {
            throw runtime_error("cnt_t must be at least 2");
        }
        if (!(Smax_ > 0.0) || !(Tmax_ > 0.0)) {
            throw runtime_error("Smax and Tmax must be positive");
        }
        if (!(eps1_ >= 0.0) || !(eps2_ >= 0.0)) {
            throw runtime_error("eps1 and eps2 must be non-negative");
        }
        if (!(relaxation_ > 0.0 && relaxation_ <= 1.0)) {
            throw runtime_error("relaxation must be in (0, 1]");
        }
        if (max_iter_ < 1) {
            throw runtime_error("max_iter must be positive");
        }

        N_ = cnt_s_ - 1;
        h_ = Smax_ / static_cast<double>(N_);
        tau_ = Tmax_ / static_cast<double>(cnt_t_ - 1);
        grids_ = GenerateGrid(0.0, Smax_, cnt_s_);
        gridt_ = GenerateGrid(0.0, Tmax_, cnt_t_);
        I_ = SearchIndexRazdela(grids_, c_Srazdel);
        if (I_ < 1 || I_ > N_ - 2) {
            throw runtime_error("bad interface index: c_Srazdel must be an internal grid node and formulas (14)-(16) need I <= N-2");
        }
    }

    void initializeState() {
        const auto rho_gas = gasFunction("initial_rho_gas");
        const auto p_gas = gasFunction("initial_p_gas");
        const auto energy_gas = gasFunction("initial_energy_gas");
        const auto v_gas = gasFunction("initial_v_gas");
        const auto r_gas = gasFunction("initial_r_gas");
        const auto rho_liq = liqFunction("initial_rho_liq");
        const auto p_liq = liqFunction("initial_p_liq");
        const auto energy_liq = liqFunction("initial_energy_liq");
        const auto v_liq = liqFunction("initial_v_liq");
        const auto r_liq = liqFunction("initial_r_liq");

        state_.rho.assign(static_cast<size_t>(N_), 0.0);
        state_.p.assign(static_cast<size_t>(N_), 0.0);
        state_.energy.assign(static_cast<size_t>(N_), 0.0);
        state_.w.assign(static_cast<size_t>(N_), 0.0);
        state_.g.assign(static_cast<size_t>(N_), 0.0);
        state_.v.assign(static_cast<size_t>(N_ + 1), 0.0);
        state_.r.assign(static_cast<size_t>(N_ + 1), 0.0);

        for (int i = 0; i <= N_; ++i) {
            const double s = grids_[static_cast<size_t>(i)];
            if (i <= I_) {
                state_.v[static_cast<size_t>(i)] = v_gas(s);
                state_.r[static_cast<size_t>(i)] = r_gas(s);
            } else {
                state_.v[static_cast<size_t>(i)] = v_liq(s);
                state_.r[static_cast<size_t>(i)] = r_liq(s);
            }
        }
        state_.v[0] = v_left_(0.0);

        for (int c = 0; c < N_; ++c) {
            const double s_half = grids_[static_cast<size_t>(c)] + 0.5 * h_;
            if (c < I_) {
                state_.rho[static_cast<size_t>(c)] = rho_gas(s_half);
                state_.p[static_cast<size_t>(c)] = p_gas(s_half);
                state_.energy[static_cast<size_t>(c)] = energy_gas(s_half);
            } else {
                state_.rho[static_cast<size_t>(c)] = rho_liq(s_half);
                state_.p[static_cast<size_t>(c)] = p_liq(s_half);
                state_.energy[static_cast<size_t>(c)] = energy_liq(s_half);
            }
        }

        for (int c = 0; c < N_; ++c) {
            state_.w[static_cast<size_t>(c)] = artificialViscosity(c, state_.v, state_.rho[static_cast<size_t>(c)]);
            state_.g[static_cast<size_t>(c)] = state_.p[static_cast<size_t>(c)] + state_.w[static_cast<size_t>(c)];
        }

        string msg;
        if (!checkState(state_, msg)) {
            throw runtime_error("bad initial state: " + msg);
        }
    }

    double artificialViscosity(int c, const vector<double>& v, double rho) const {
        const double vs = (v[static_cast<size_t>(c + 1)] - v[static_cast<size_t>(c)]) / h_;
        if (vs >= 0.0) {
            return 0.0;
        }

        if (fabs(viscosity_type_ - 1.0) < 1e-14) {
            const double mu0 = (gamma_gas + 1.0) * k * k / (2.0 * pi * pi);
            const double mu = mu0 * h_ * h_;
            return mu * rho * vs * vs;
        }
        return -nu * rho * vs;
    }

    bool checkState(const State& y, string& msg) const {
        if (!isFiniteVector(y.r) || !isFiniteVector(y.v) || !isFiniteVector(y.rho) ||
            !isFiniteVector(y.p) || !isFiniteVector(y.energy) || !isFiniteVector(y.w) ||
            !isFiniteVector(y.g)) {
            msg = "non-finite value";
            return false;
        }
        for (int i = 0; i <= N_; ++i) {
            const double ri = y.r[static_cast<size_t>(i)];
            if (ri < 0.0) {
                msg = "negative radius";
                return false;
            }
            if (i > 0 && !(ri > y.r[static_cast<size_t>(i - 1)])) {
                msg = "radii are not strictly increasing";
                return false;
            }
        }
        for (int c = 0; c < I_; ++c) {
            if (!(y.rho[static_cast<size_t>(c)] > 0.0)) {
                msg = "non-positive gas density";
                return false;
            }
            if (!(y.energy[static_cast<size_t>(c)] > 0.0)) {
                msg = "non-positive gas energy";
                return false;
            }
            if (!(y.p[static_cast<size_t>(c)] > 0.0)) {
                msg = "non-positive gas pressure";
                return false;
            }
        }
        return true;
    }

    double vectorDefect(const vector<double>& a, const vector<double>& b) const {
        double max_defect = 0.0;
        for (size_t i = 0; i < a.size(); ++i) {
            const double denominator = eps2_ + eps1_ * fabs(b[i]);
            max_defect = max(max_defect, fabs(a[i] - b[i]) / denominator);
        }
        return max_defect;
    }

    double stateDefect(const State& a, const State& b) const {
        double defect = 0.0;
        defect = max(defect, vectorDefect(a.rho, b.rho));
        defect = max(defect, vectorDefect(a.p, b.p));
        defect = max(defect, vectorDefect(a.energy, b.energy));
        defect = max(defect, vectorDefect(a.v, b.v));
        defect = max(defect, vectorDefect(a.r, b.r));
        return defect;
    }

    State relaxedState(const State& raw, const State& previous_iteration) const {
        if (relaxation_ >= 0.999999999) {
            return raw;
        }

        State z = raw;
        const double a = relaxation_;
        auto blend = [a](vector<double>& dst, const vector<double>& x, const vector<double>& y) {
            for (size_t i = 0; i < dst.size(); ++i) {
                dst[i] = a * x[i] + (1.0 - a) * y[i];
            }
        };

        blend(z.rho, raw.rho, previous_iteration.rho);
        blend(z.p, raw.p, previous_iteration.p);
        blend(z.energy, raw.energy, previous_iteration.energy);
        blend(z.v, raw.v, previous_iteration.v);
        blend(z.r, raw.r, previous_iteration.r);

        z.v[0] = raw.v[0];
        z.r[0] = raw.r[0];
        for (int c = I_; c < N_; ++c) {
            z.rho[static_cast<size_t>(c)] = state_.rho[static_cast<size_t>(c)];
            z.energy[static_cast<size_t>(c)] = state_.energy[static_cast<size_t>(c)];
        }
        for (int c = 0; c < N_; ++c) {
            z.w[static_cast<size_t>(c)] = artificialViscosity(c, z.v, z.rho[static_cast<size_t>(c)]);
            z.g[static_cast<size_t>(c)] = z.p[static_cast<size_t>(c)] + z.w[static_cast<size_t>(c)];
        }
        return z;
    }

    StepResult computeImplicitFormulaUpdate(double dt, double t_next, const State& k_state, State& next) const {
        StepResult result;
        next = state_;

        next.v[0] = v_left_(t_next);
        next.r[0] = state_.r[0] + 0.5 * dt * (state_.v[0] + next.v[0]);

        for (int i = 1; i <= I_; ++i) {
            const double R = Rgeom(k_state.r[static_cast<size_t>(i)], state_.r[static_cast<size_t>(i)]);
            const double grad_old = (state_.g[static_cast<size_t>(i)] - state_.g[static_cast<size_t>(i - 1)]) / h_;
            const double grad_k = (k_state.g[static_cast<size_t>(i)] - k_state.g[static_cast<size_t>(i - 1)]) / h_;
            next.v[static_cast<size_t>(i)] = state_.v[static_cast<size_t>(i)] -
                dt * R * ((1.0 - sigma_) * grad_old + sigma_ * grad_k);
            next.r[static_cast<size_t>(i)] = state_.r[static_cast<size_t>(i)] +
                0.5 * dt * (state_.v[static_cast<size_t>(i)] + next.v[static_cast<size_t>(i)]);
        }

        for (int c = 0; c < I_; ++c) {
            const double volume = (cube(next.r[static_cast<size_t>(c + 1)]) - cube(next.r[static_cast<size_t>(c)])) / (3.0 * h_);
            if (!(volume > 0.0) || !isfinite(volume)) {
                result.message = "bad gas cell volume";
                return result;
            }
            next.rho[static_cast<size_t>(c)] = 1.0 / volume;

            const double flux_right = Rgeom(next.r[static_cast<size_t>(c + 1)], state_.r[static_cast<size_t>(c + 1)]) *
                0.5 * (state_.v[static_cast<size_t>(c + 1)] + next.v[static_cast<size_t>(c + 1)]);
            const double flux_left = Rgeom(next.r[static_cast<size_t>(c)], state_.r[static_cast<size_t>(c)]) *
                0.5 * (state_.v[static_cast<size_t>(c)] + next.v[static_cast<size_t>(c)]);
            const double div_flux = (flux_right - flux_left) / h_;
            const double g_mix = (1.0 - sigma_) * state_.g[static_cast<size_t>(c)] +
                                 sigma_ * k_state.g[static_cast<size_t>(c)];

            next.energy[static_cast<size_t>(c)] = state_.energy[static_cast<size_t>(c)] - dt * g_mix * div_flux;
            next.p[static_cast<size_t>(c)] = (gamma_gas - 1.0) * next.rho[static_cast<size_t>(c)] * next.energy[static_cast<size_t>(c)];
            next.w[static_cast<size_t>(c)] = artificialViscosity(c, next.v, next.rho[static_cast<size_t>(c)]);
            next.g[static_cast<size_t>(c)] = next.p[static_cast<size_t>(c)] + next.w[static_cast<size_t>(c)];
        }

        for (int i = I_; i <= N_ - 1; ++i) {
            const double R_left = Rgeom(next.r[static_cast<size_t>(i)], state_.r[static_cast<size_t>(i)]);
            const double R_right = Rgeom(k_state.r[static_cast<size_t>(i + 1)], state_.r[static_cast<size_t>(i + 1)]);
            if (!(R_right > 0.0) || !isfinite(R_right)) {
                result.message = "bad liquid metric factor";
                return result;
            }
            next.v[static_cast<size_t>(i + 1)] =
                (R_left / R_right) * (state_.v[static_cast<size_t>(i)] + next.v[static_cast<size_t>(i)]) -
                state_.v[static_cast<size_t>(i + 1)];
            next.r[static_cast<size_t>(i + 1)] = state_.r[static_cast<size_t>(i + 1)] +
                0.5 * dt * (state_.v[static_cast<size_t>(i + 1)] + next.v[static_cast<size_t>(i + 1)]);
        }

        for (int c = I_; c < N_; ++c) {
            next.rho[static_cast<size_t>(c)] = state_.rho[static_cast<size_t>(c)];
            next.energy[static_cast<size_t>(c)] = state_.energy[static_cast<size_t>(c)];
            next.w[static_cast<size_t>(c)] = artificialViscosity(c, next.v, next.rho[static_cast<size_t>(c)]);
        }

        const int left_cell = I_ + 1;
        const double r_left = 0.5 * (next.r[static_cast<size_t>(I_ + 1)] + next.r[static_cast<size_t>(I_ + 2)]);
        const double r_right = 0.5 * (next.r[static_cast<size_t>(N_ - 1)] + next.r[static_cast<size_t>(N_)]);
        if (!(r_right > 0.0) || !isfinite(r_left) || !isfinite(r_right)) {
            result.message = "bad radius in artificial boundary condition";
            return result;
        }

        if (fabs(gutype_ - 1.0) < 1e-14) {
            const double kinetic_left = 0.25 * next.rho[static_cast<size_t>(left_cell)] *
                (sqr(next.v[static_cast<size_t>(I_ + 1)]) + sqr(next.v[static_cast<size_t>(I_ + 2)]));
            const double kinetic_right = 0.25 * next.rho[static_cast<size_t>(N_ - 1)] *
                (sqr(next.v[static_cast<size_t>(N_ - 1)]) + sqr(next.v[static_cast<size_t>(N_)]));
            const double P_left = (1.0 - sigma_) * state_.g[static_cast<size_t>(left_cell)] +
                sigma_ * k_state.g[static_cast<size_t>(left_cell)] + kinetic_left;
            next.g[static_cast<size_t>(N_ - 1)] =
                (P_left * r_left / r_right - (1.0 - sigma_) * state_.g[static_cast<size_t>(N_ - 1)] - kinetic_right) / sigma_;
        } else {
            const double g_left = (1.0 - sigma_) * state_.g[static_cast<size_t>(left_cell)] +
                sigma_ * k_state.g[static_cast<size_t>(left_cell)];
            next.g[static_cast<size_t>(N_ - 1)] =
                (g_left * r_left / r_right - (1.0 - sigma_) * state_.g[static_cast<size_t>(N_ - 1)]) / sigma_;
        }
        next.p[static_cast<size_t>(N_ - 1)] = next.g[static_cast<size_t>(N_ - 1)] - next.w[static_cast<size_t>(N_ - 1)];

        for (int i = N_ - 1; i >= I_ + 1; --i) {
            const double R = Rgeom(next.r[static_cast<size_t>(i)], state_.r[static_cast<size_t>(i)]);
            if (!(R > 0.0) || !isfinite(R)) {
                result.message = "bad R while integrating liquid pressure";
                return result;
            }
            const double old_grad_part = (1.0 - sigma_) *
                (state_.g[static_cast<size_t>(i)] - state_.g[static_cast<size_t>(i - 1)]) / h_;
            next.g[static_cast<size_t>(i - 1)] = next.g[static_cast<size_t>(i)] + (h_ / sigma_) *
                ((next.v[static_cast<size_t>(i)] - state_.v[static_cast<size_t>(i)]) / (dt * R) + old_grad_part);
            next.p[static_cast<size_t>(i - 1)] = next.g[static_cast<size_t>(i - 1)] - next.w[static_cast<size_t>(i - 1)];
        }

        result.ok = true;
        return result;
    }

    StepResult tryImplicitStep(double dt, double t_next, State& accepted_state) const {
        State iteration = state_;
        State raw = state_;
        StepResult result;

        for (int iter = 1; iter <= max_iter_; ++iter) {
            StepResult raw_result = computeImplicitFormulaUpdate(dt, t_next, iteration, raw);
            if (!raw_result.ok) {
                return raw_result;
            }

            string msg;
            if (!checkState(raw, msg)) {
                raw_result.message = msg;
                return raw_result;
            }

            const double defect = stateDefect(raw, iteration);
            result.iterations = iter;
            result.defect = defect;
            if (defect <= 1.0) {
                result.ok = true;
                result.converged = true;
                accepted_state = std::move(raw);
                return result;
            }

            State relaxed = relaxedState(raw, iteration);
            if (!checkState(relaxed, msg)) {
                result.message = msg;
                return result;
            }
            iteration = std::move(relaxed);
        }

        result.ok = true;
        result.converged = false;
        result.message = "max_iter reached";
        return result;
    }

    StepResult computeSigmaZeroStep(double dt, double t_next, State& next) const {
        StepResult result;
        next = state_;
        next.v[0] = v_left_(t_next);
        next.r[0] = state_.r[0] + 0.5 * dt * (state_.v[0] + next.v[0]);

        for (int i = 1; i <= I_; ++i) {
            const double R = sqr(state_.r[static_cast<size_t>(i)]);
            const double grad = (state_.g[static_cast<size_t>(i)] - state_.g[static_cast<size_t>(i - 1)]) / h_;
            next.v[static_cast<size_t>(i)] = state_.v[static_cast<size_t>(i)] - dt * R * grad;
            next.r[static_cast<size_t>(i)] = state_.r[static_cast<size_t>(i)] +
                0.5 * dt * (state_.v[static_cast<size_t>(i)] + next.v[static_cast<size_t>(i)]);
        }

        for (int c = 0; c < I_; ++c) {
            const double volume = (cube(next.r[static_cast<size_t>(c + 1)]) - cube(next.r[static_cast<size_t>(c)])) / (3.0 * h_);
            if (!(volume > 0.0) || !isfinite(volume)) {
                result.message = "bad gas cell volume";
                return result;
            }
            next.rho[static_cast<size_t>(c)] = 1.0 / volume;
            const double flux_right = Rgeom(next.r[static_cast<size_t>(c + 1)], state_.r[static_cast<size_t>(c + 1)]) *
                0.5 * (state_.v[static_cast<size_t>(c + 1)] + next.v[static_cast<size_t>(c + 1)]);
            const double flux_left = Rgeom(next.r[static_cast<size_t>(c)], state_.r[static_cast<size_t>(c)]) *
                0.5 * (state_.v[static_cast<size_t>(c)] + next.v[static_cast<size_t>(c)]);
            next.energy[static_cast<size_t>(c)] = state_.energy[static_cast<size_t>(c)] -
                dt * state_.g[static_cast<size_t>(c)] * (flux_right - flux_left) / h_;
            next.p[static_cast<size_t>(c)] = (gamma_gas - 1.0) * next.rho[static_cast<size_t>(c)] * next.energy[static_cast<size_t>(c)];
            next.w[static_cast<size_t>(c)] = artificialViscosity(c, next.v, next.rho[static_cast<size_t>(c)]);
            next.g[static_cast<size_t>(c)] = next.p[static_cast<size_t>(c)] + next.w[static_cast<size_t>(c)];
        }

        for (int i = I_; i <= N_ - 1; ++i) {
            const double R_left = Rgeom(next.r[static_cast<size_t>(i)], state_.r[static_cast<size_t>(i)]);
            const double R_right = sqr(state_.r[static_cast<size_t>(i + 1)]);
            if (!(R_right > 0.0) || !isfinite(R_right)) {
                result.message = "bad liquid metric factor";
                return result;
            }
            next.v[static_cast<size_t>(i + 1)] =
                (R_left / R_right) * (state_.v[static_cast<size_t>(i)] + next.v[static_cast<size_t>(i)]) -
                state_.v[static_cast<size_t>(i + 1)];
            next.r[static_cast<size_t>(i + 1)] = state_.r[static_cast<size_t>(i + 1)] +
                0.5 * dt * (state_.v[static_cast<size_t>(i + 1)] + next.v[static_cast<size_t>(i + 1)]);
        }

        for (int c = I_; c < N_; ++c) {
            next.rho[static_cast<size_t>(c)] = state_.rho[static_cast<size_t>(c)];
            next.energy[static_cast<size_t>(c)] = state_.energy[static_cast<size_t>(c)];
            next.w[static_cast<size_t>(c)] = artificialViscosity(c, next.v, next.rho[static_cast<size_t>(c)]);
        }

        const int left_cell = I_ + 1;
        const double r_left = 0.5 * (next.r[static_cast<size_t>(I_ + 1)] + next.r[static_cast<size_t>(I_ + 2)]);
        const double r_right = 0.5 * (next.r[static_cast<size_t>(N_ - 1)] + next.r[static_cast<size_t>(N_)]);
        if (fabs(gutype_ - 1.0) < 1e-14) {
            const double kinetic_left = 0.25 * next.rho[static_cast<size_t>(left_cell)] *
                (sqr(next.v[static_cast<size_t>(I_ + 1)]) + sqr(next.v[static_cast<size_t>(I_ + 2)]));
            const double kinetic_right = 0.25 * next.rho[static_cast<size_t>(N_ - 1)] *
                (sqr(next.v[static_cast<size_t>(N_ - 1)]) + sqr(next.v[static_cast<size_t>(N_)]));
            next.g[static_cast<size_t>(N_ - 1)] =
                (state_.g[static_cast<size_t>(left_cell)] + kinetic_left) * r_left / r_right - kinetic_right;
        } else {
            next.g[static_cast<size_t>(N_ - 1)] = state_.g[static_cast<size_t>(left_cell)] * r_left / r_right;
        }
        next.p[static_cast<size_t>(N_ - 1)] = next.g[static_cast<size_t>(N_ - 1)] - next.w[static_cast<size_t>(N_ - 1)];

        for (int i = N_ - 1; i >= I_ + 1; --i) {
            const double R = Rgeom(next.r[static_cast<size_t>(i)], state_.r[static_cast<size_t>(i)]);
            if (!(R > 0.0) || !isfinite(R)) {
                result.message = "bad R while integrating liquid pressure";
                return result;
            }
            next.g[static_cast<size_t>(i - 1)] = next.g[static_cast<size_t>(i)] +
                h_ * (next.v[static_cast<size_t>(i)] - state_.v[static_cast<size_t>(i)]) / (dt * R);
            next.p[static_cast<size_t>(i - 1)] = next.g[static_cast<size_t>(i - 1)] - next.w[static_cast<size_t>(i - 1)];
        }

        string msg;
        if (!checkState(next, msg)) {
            result.message = msg;
            return result;
        }
        result.ok = true;
        result.converged = true;
        result.iterations = 1;
        result.defect = 0.0;
        return result;
    }

    void saveHistory() {
        if (!history_enabled_) {
            return;
        }
        rho_history_.push_back(state_.rho);
        p_history_.push_back(state_.p);
        energy_history_.push_back(state_.energy);
        v_history_.push_back(state_.v);
        r_history_.push_back(state_.r);
    }

    void writeHistoryFiles() const {
        if (!history_enabled_) {
            return;
        }
        writeTableToFile(rho_history_, "rho.txt");
        writeTableToFile(p_history_, "pressure.txt");
        writeTableToFile(energy_history_, "energy.txt");
        writeTableToFile(v_history_, "velocity.txt");
        writeTableToFile(r_history_, "r.txt");
    }

    void writeCsvHeader(ofstream& csv) const {
        csv << "time,kind,index,s,rho,p,energy,w,g,r,v\n";
    }

    void writeCsv(ofstream& csv, double time) const {
        csv << setprecision(17);
        for (int c = 0; c < N_; ++c) {
            const double s = (static_cast<double>(c) + 0.5) * h_;
            csv << time << ",cell," << c << ',' << s << ','
                << state_.rho[static_cast<size_t>(c)] << ','
                << state_.p[static_cast<size_t>(c)] << ','
                << state_.energy[static_cast<size_t>(c)] << ','
                << state_.w[static_cast<size_t>(c)] << ','
                << state_.g[static_cast<size_t>(c)] << ",,\n";
        }
        for (int i = 0; i <= N_; ++i) {
            const double s = static_cast<double>(i) * h_;
            csv << time << ",node," << i << ',' << s << ",,,,,"
                << state_.r[static_cast<size_t>(i)] << ','
                << state_.v[static_cast<size_t>(i)] << '\n';
        }
    }
};

} // namespace hydro_fixed

void HydroGuGalanin(unordered_map<string, double>& params,
                    unordered_map<string, function<double(double)>> fun_gas,
                    unordered_map<string, function<double(double)>> fun_liq,
                    double (&v_left_function)(double t)) {
    hydro_fixed::HydroSolver solver(params, std::move(fun_gas), std::move(fun_liq), v_left_function);
    solver.runImplicitSigmaPositive();
}

void HydroGuGalaninSigmazero(unordered_map<string, double>& params,
                             unordered_map<string, function<double(double)>> fun_gas,
                             unordered_map<string, function<double(double)>> fun_liq,
                             double (&v_left_function)(double t)) {
    params["sigma"] = 0.0;
    hydro_fixed::HydroSolver solver(params, std::move(fun_gas), std::move(fun_liq), v_left_function);
    solver.runSigmaZeroExplicit();
}

int main() {
    unordered_map<string, double> params = {
        {"viscosity", 1},
        {"cnt_s", 9},
        {"cnt_t", 301.0},
        {"Smax", 8.0},
        {"Tmax", 6},
        {"sigma", 0.5},
        {"eps1", 1e-5},
        {"eps2", 1e-12},
        {"History", 1},
        {"Gutype", 1},
        {"debug", 0}
    };

    unordered_map<string, function<double(double)>> fun_gas = {
        {"initial_rho_gas", initial_rho_gas},
        {"initial_p_gas", initial_p_gas},
        {"initial_energy_gas", initial_energy_gas},
        {"initial_v_gas", initial_v_gas},
        {"initial_r_gas", initial_r_gas}
    };

    unordered_map<string, function<double(double)>> fun_liq = {
        {"initial_rho_liq", initial_rho_liq},
        {"initial_p_liq", initial_p_liq},
        {"initial_energy_liq", initial_energy_liq},
        {"initial_v_liq", initial_v_liq},
        {"initial_r_liq", initial_r_liq}
    };

    try {
        HydroGuGalanin(params, fun_gas, fun_liq, v_left);
        // HydroGuGalaninSigmazero(params, fun_gas, fun_liq, v_left);
    } catch (const exception& e) {
        cerr << "ERROR: " << e.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
