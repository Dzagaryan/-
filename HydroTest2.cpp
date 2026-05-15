#include <iostream>
#include <vector>
#include <unordered_map>
#include <iomanip> 
#include <fstream>
#include <functional>
using namespace std;
const double gamma = 5.0/3.0;
const double c_Srazdel = 4;
const double nu = 0;
const double pi = 3.14159265358979;
const double k = 0;
const double mu = (gamma+1)/(2 * pi * pi) * k * k;


double initial_rho_gas(double s) {
    return 1;
}

double initial_p_gas(double s) {
    return 1;
}

double initial_energy_gas(double s) {
    return initial_p_gas(s) / ((gamma - 1) * (initial_rho_gas(s)));
}

double initial_v_gas(double s) {
    return 0;
}

double initial_r_gas(double s) {
    return pow(3.0 * s / initial_rho_gas(s), 1.0 / 3.0);
}

double initial_rho_liq(double s) {
    return 10;
}

double initial_p_liq(double s) {
    return 1;
}

double initial_energy_liq(double s) {
    return 1.5;
}

double initial_v_liq(double s) {
    return 0;
}

double initial_r_liq(double s) {
    return pow(3 * (s - c_Srazdel) / initial_rho_liq(s) + pow(initial_r_gas(c_Srazdel), 3), 1.0 / 3.0);
}


double v_left(double t) {
    return 0;
}
void Print(vector<double>& list) {
    for (auto& el : list) {
        cout << el << " ";
    }
    cout << endl;
}

void writeTableToFile(const vector<vector<double>>& data,
    const string& filename,
    char delimiter = ' ',
    int precision = 3) {
    ofstream out(filename);
    if (!out.is_open()) {
        return;
    }

    for (const auto& row : data) {
        for (size_t i = 0; i < row.size(); ++i) {
            out << std::fixed << std::setprecision(precision) << row[i];
            if (i != row.size() - 1) {
                out << delimiter;
            }
        }
        out << '\n';
    }
}

int SearchIndexRazdela(vector<double>& grids, double Srazdela) {

    for (int i = 0; i < grids.size(); i++) {
        if (fabs(grids[i] - Srazdela) < 1e-8) {
            return i;
        }
    }
    return -1;
}

vector<double> GenerateGrid(double start, double end, int n) {


    //n - количество точек
    double h = (end - start) / (n - 1);

    vector<double> setka{};
    double curx = start;
    for (int i = 0; i < n; i++) {
        curx = start + i * h;

        setka.push_back(curx);

    }

    return setka;
}
bool Criterion(int cnt_s, double eps1, double eps2, vector<double>& rho_prev, vector<double>& p_prev, vector<double>& energy_prev, vector<double>& v_prev, vector<double>& r_prev,
    vector<double>& rho_next, vector<double>& p_next, vector<double>& energy_next, vector<double>& v_next, vector<double>& r_next) {
    int flag = 1;
    bool tmp1, tmp2, tmp3, tmp4, tmp5;

    for (int i = 0; i < cnt_s - 1; i++) {
        tmp1 = (abs(rho_next[i] - rho_prev[i])) <= (eps1 * abs(rho_prev[i]) + eps2);
        tmp2 = (abs(p_next[i] - p_prev[i])) <= (eps1 * abs(p_prev[i]) + eps2);
        tmp3 = (abs(energy_next[i] - energy_prev[i])) <= (eps1 * abs(energy_prev[i]) + eps2);
        tmp4 = (abs(v_next[i] - v_prev[i])) <= (eps1 * abs(v_prev[i]) + eps2);
        tmp5 = (abs(r_next[i] - r_prev[i])) <= (eps1 * abs(r_prev[i]) + eps2);

        // Если хотя бы одна переменная не удовлетворяет условию, останова нет
        if (!(tmp1 && tmp2 && tmp3 && tmp4 && tmp5)) {
            flag = 0;
            break;
        }
    }

    tmp4 = (abs(v_next[cnt_s - 1] - v_prev[cnt_s - 1])) <= (eps1 * abs(v_prev[cnt_s - 1]) + eps2);
    tmp5 = (abs(r_next[cnt_s - 1] - r_prev[cnt_s - 1])) <= (eps1 * abs(r_prev[cnt_s - 1]) + eps2);
    if (flag && tmp4 && tmp5) {
        return 1;
    }
    return 0;

}

void HydroGuGalanin(unordered_map<string, double>& params, unordered_map<string, function<double(double)>> fun_gas,
    unordered_map<string, function<double(double)>> fun_liq, double(&v_left)(double t)) {

    //params - это все параметры(колво узлов по s, t, Smax, Tmax, sigma, eps1, eps2)
    double debug = params["debug"], History = params["History"], cnt_s = params["cnt_s"], cnt_t = params["cnt_t"], Smax = params["Smax"], Tmax = params["Tmax"];
    double quad_viscosity = params["viscosity"];
    
    double Gutype = params["Gutype"], sigma = params["sigma"], eps1 = params["eps1"], eps2 = params["eps2"], tau = Tmax / (cnt_t - 1), h = Smax / (cnt_s - 1);
    vector<double> gridt = GenerateGrid(0, Tmax, cnt_t), grids = GenerateGrid(0, Smax, cnt_s);
    vector<double> rho_j_prev(cnt_s - 1), p_j_prev(cnt_s - 1), energy_j_prev(cnt_s - 1), v_j_prev(cnt_s), r_j_prev(cnt_s), w_j_prev(cnt_s-1);

    int irazdel = SearchIndexRazdela(grids, c_Srazdel);
    //Учтем Ну
    vector<vector<double>> rho{}, p{}, energy{}, v{}, r{};
    for (int i = 0; i <= irazdel - 1; i++) {
        rho_j_prev[i] = fun_gas["initial_rho_gas"](grids[i] + 0.5 * h);
        p_j_prev[i] = fun_gas["initial_p_gas"](grids[i] + 0.5 * h);
        energy_j_prev[i] = fun_gas["initial_energy_gas"](grids[i] + 0.5 * h);

        v_j_prev[i] = fun_gas["initial_v_gas"](grids[i]);
        r_j_prev[i] = fun_gas["initial_r_gas"](grids[i]);
    }

    for (int i = irazdel; i < cnt_s - 1; i++) {
        rho_j_prev[i] = fun_liq["initial_rho_liq"](grids[i] + 0.5 * h);
        p_j_prev[i] = fun_liq["initial_p_liq"](grids[i] + 0.5 * h);
        energy_j_prev[i] = fun_liq["initial_energy_liq"](grids[i] + 0.5 * h);

        v_j_prev[i] = fun_liq["initial_v_liq"](grids[i]);
        r_j_prev[i] = fun_liq["initial_r_liq"](grids[i]);
    }

    v_j_prev[cnt_s - 1] = fun_liq["initial_v_liq"](grids[cnt_s - 1]);
    r_j_prev[cnt_s - 1] = fun_liq["initial_r_liq"](grids[cnt_s - 1]);


    //Print(r_j_prev);
    // учтем гу

    v_j_prev[0] = v_left(0);

    for (int i = 0; i < cnt_s - 1; i++) {
        if (quad_viscosity != 1) {
            if ((v_j_prev[i + 1] - v_j_prev[i]) < 0) {
                w_j_prev[i] = -(v_j_prev[i + 1] - v_j_prev[i]) * nu * rho_j_prev[i];
            }
            else {
                w_j_prev[i] = 0;
            }
        }

        else {
            if ((v_j_prev[i + 1] - v_j_prev[i]) < 0) {
                w_j_prev[i] = (v_j_prev[i + 1] - v_j_prev[i]) * (v_j_prev[i + 1] - v_j_prev[i]) * mu * rho_j_prev[i];
            }
            else {
                w_j_prev[i] = 0;
            }

        }
        
    }
    if (History == 1) {
        rho.push_back(rho_j_prev);
        p.push_back(p_j_prev);
        energy.push_back(energy_j_prev);
        v.push_back(v_j_prev);
        r.push_back(r_j_prev);


        
    }

    vector<double> rho_k_prev(cnt_s - 1), p_k_prev(cnt_s - 1), energy_k_prev(cnt_s - 1), v_k_prev(cnt_s), r_k_prev(cnt_s), w_k_prev(cnt_s-1);
    vector<double> rho_k_next(cnt_s - 1, 1e9), p_k_next(cnt_s - 1, 1e9), energy_k_next(cnt_s - 1, 1e9), v_k_next(cnt_s, 1e9), r_k_next(cnt_s, 1e9), w_k_next(cnt_s-1, 1e9);
    double R, R_prev, R_next, p_weighted, v_half_prev, v_half_next, left, v_squared;
    int iter = 0;
    for (int j = 1; j < 2; j++) {

        rho_k_prev = rho_j_prev;
        p_k_prev = p_j_prev;
        energy_k_prev = energy_j_prev;
        v_k_prev = v_j_prev;
        r_k_prev = r_j_prev;
        w_k_prev = w_j_prev;

        /*cout << "j = " << j << endl;

        cout << "rho: ";
        Print(rho_j_prev);
        cout << endl;
        cout << "p: ";
        Print(p_j_prev);
        cout << endl;
        cout << "energy: ";
        Print(energy_j_prev);
        cout << endl;

        cout << "v: ";
        Print(v_j_prev);

        cout << endl;
        cout << "r: ";
        Print(r_j_prev);
        cout << endl;*/

        /*Print(rho_k_prev);
        cout << endl;
        Print(p_k_prev);
        cout << endl;
        Print(energy_k_prev);
        cout << endl;
        Print(v_k_prev);

        cout << endl;
        Print(r_k_prev);
        cout << endl;*/

        rho_k_next.assign(cnt_s - 1, 1e9), w_k_next.assign(cnt_s-1, 1e9), p_k_next.assign(cnt_s - 1, 1e9), energy_k_next.assign(cnt_s - 1, 1e9), v_k_next.assign(cnt_s, 1e9), r_k_next.assign(cnt_s, 1e9);
        iter = 0;
        while (!Criterion(cnt_s, eps1, eps2, rho_k_next, p_k_next, energy_k_next, v_k_next,
            r_k_next, rho_k_prev, p_k_prev, energy_k_prev, v_k_prev, r_k_prev) && iter < 100) {


            /*cout << "iter = " << iter << endl;

            cout << "rho: ";
            Print(rho_k_prev);
            cout << endl;
            cout << "p: ";
            Print(p_k_prev);
            cout << endl;
            cout << "energy: ";
            Print(energy_k_prev);
            cout << endl;

            cout << "v: ";
            Print(v_k_prev);

            cout << endl;
            cout << "r: ";
            Print(r_k_prev);
            cout << endl;*/
          

            // Газ


            //скорость и эйлерова координата в газе
            v_k_next[0] = v_left(gridt[j]);
            r_k_next[0] = r_j_prev[0] + tau * 0.5 * (v_k_next[0] + v_j_prev[0]);

            for (int i = 1; i <= irazdel; i++) {
                R = ((r_k_prev[i]) * (r_k_prev[i]) + (r_k_prev[i] * r_j_prev[i]) + (r_j_prev[i] * r_j_prev[i])) / 3.0;
                
                v_k_next[i] = v_j_prev[i] - tau * R * ((1 - sigma) * ((p_j_prev[i] + w_j_prev[i] - p_j_prev[i - 1] - w_j_prev[i - 1]) / h) + sigma * ((p_k_prev[i] - p_k_prev[i - 1] + w_k_prev[i] - w_k_prev[i - 1]) / h));
                r_k_next[i] = r_j_prev[i] + tau * 0.5 * (v_k_next[i] + v_j_prev[i]);

                /*if (isnan(v_k_next[i]) || isinf(v_k_next[i]) || abs(v_k_next[i]) > 1e5) {
                    cout << "stroka 218 is none, R = " << iter << "\n";
                }

                if (isnan(r_k_next[i]) || isinf(r_k_next[i]) || abs(r_k_next[i]) > 1e5) {
                    cout << "stroka 219 is none\n";
                }*/
            }

            /*if (j == 1 && iter == 0) {
                v_k_next[irazdel] = v_k_next[irazdel - 1];
                r_k_next[irazdel] = r_j_prev[irazdel] + tau * 0.5 * (v_k_next[irazdel] + v_j_prev[irazdel]);
            }*/


            /*v_k_next[irazdel] = v_k_next[irazdel - 1];
            r_k_next[irazdel] = r_k_next[irazdel - 1];*/


            //плотность в газе
            for (int i = 0; i < irazdel; i++) {
                rho_k_next[i] = 3.0 * h / (pow(r_k_next[i + 1], 3.0) - pow(r_k_next[i], 3.0));
                /*if (abs(pow(r_k_next[i + 1], 3.0) - pow(r_k_next[i], 3.0)) < 1e10) {
                    cout << "229 stroka\n";
                }*/
            }


            // плотность внутренняя энергия и давление в газе

            for (int i = 0; i < irazdel; i++) {
                R_prev = ((r_k_next[i]) * (r_k_next[i]) + (r_k_next[i] * r_j_prev[i]) + (r_j_prev[i] * r_j_prev[i])) / 3.0;
                R_next = ((r_k_next[i + 1]) * (r_k_next[i + 1]) + (r_k_next[i + 1] * r_j_prev[i + 1]) + (r_j_prev[i + 1] * r_j_prev[i + 1])) / 3.0;
                p_weighted = (1 - sigma) * (p_j_prev[i] + w_j_prev[i]) + sigma * (p_k_prev[i] + w_k_prev[i]);
                v_half_prev = 0.5 * (v_j_prev[i] + v_k_next[i]);
                v_half_next = 0.5 * (v_j_prev[i + 1] + v_k_next[i + 1]);

                //rho_k_next[i] = 1.0 / (1.0 / rho_k_prev[i] + tau * (R_next * v_half_next - R_prev * v_half_prev) / h);

                /*if (abs(rho_k_prev[i]) < 1e-5) {
                    cout << "245 stroka\n";
                }
                if (isnan(rho_k_next[i]) || isinf(rho_k_next[i]) || abs(rho_k_next[i]) > 1e5) {
                    cout << "stroka 252 is none\n";
                }

                
                if (isnan(energy_k_next[i]) || isinf(energy_k_next[i]) || abs(energy_k_next[i]) > 1e5) {
                    cout << "stroka 261 is none\n";
                }*/

                energy_k_next[i] = energy_j_prev[i] - tau * p_weighted * (R_next * v_half_next - R_prev * v_half_prev) / h;
                p_k_next[i] = (gamma - 1) * rho_k_next[i] * energy_k_next[i];

                if (quad_viscosity != 1) {
                    if ((v_k_next[i + 1] - v_k_next[i]) < 0) {
                        w_k_next[i] = -(v_k_next[i + 1] - v_k_next[i]) * nu * rho_k_next[i];
                    }
                    else {
                        w_k_next[i] = 0;
                    }
                }

                else {

                    
                    if ((v_k_next[i + 1] - v_k_next[i]) < 0) {
                        
                        w_k_next[i] = (v_k_next[i + 1] - v_k_next[i]) * (v_k_next[i + 1] - v_k_next[i]) * mu * rho_k_next[i];
                    }
                    else {
                        w_k_next[i] = 0;
                    }

                }
            }


            //Жидкость


            for (int i = irazdel + 1; i < cnt_s; i++) {
                R_prev = ((r_k_next[i - 1]) * (r_k_next[i - 1]) + (r_k_next[i - 1] * r_j_prev[i - 1]) + (r_j_prev[i - 1] * r_j_prev[i - 1]));
                R_next = ((r_k_prev[i]) * (r_k_prev[i]) + (r_k_prev[i] * r_j_prev[i]) + (r_j_prev[i] * r_j_prev[i]));
                v_k_next[i] = R_prev * (v_j_prev[i - 1] + v_k_next[i - 1]) / R_next - v_j_prev[i];
                r_k_next[i] = r_j_prev[i] + tau * 0.5 * (v_k_next[i] + v_j_prev[i]);
                
                /*if (iter == 1 && i == irazdel + 1) {
                    cout << R_next << endl;
                }
                if (abs(R_next) < 1e-5) {
                    cout << "258 stroka\n";
                }

                if (isnan(v_k_next[i]) || isinf(v_k_next[i]) || abs(v_k_next[i]) > 1e5) {
                    cout << "stroka 277 is none," << R_next << "\n";
                }
                if (isnan(r_k_next[i]) || isinf(r_k_next[i]) || abs(r_k_next[i]) > 1e5) {
                    cout << "stroka 281 is none\n";
                }*/
                rho_k_next[i - 1] = rho_k_prev[i - 1];
                energy_k_next[i - 1] = energy_k_prev[i - 1];

            }
            
            for (int i = irazdel; i < cnt_s - 1; i++) {
                if (quad_viscosity != 1) {
                    if ((v_k_next[i + 1] - v_k_next[i]) < 0) {
                        w_k_next[i] = -(v_k_next[i + 1] - v_k_next[i]) * nu * rho_k_next[i];
                    }
                    else {
                        w_k_next[i] = 0;
                    }
                }

                else {
                    if ((v_k_next[i + 1] - v_k_next[i]) < 0) {
                        w_k_next[i] = (v_k_next[i + 1] - v_k_next[i]) * (v_k_next[i + 1] - v_k_next[i]) * mu * rho_k_next[i];
                    }
                    else {
                        w_k_next[i] = 0;
                    }

                }
            }

            if (Gutype == 1) {
                p_weighted = (1 - sigma) * (p_j_prev[irazdel + 1] + w_j_prev[irazdel + 1]) + sigma * (p_k_prev[irazdel + 1] + w_k_prev[irazdel + 1]);
                v_squared = 0.5 * (v_k_next[irazdel + 2] * v_k_next[irazdel + 2] + v_k_next[irazdel + 1] * v_k_next[irazdel + 1]);

                left = (p_weighted + 0.5 * rho_k_next[irazdel + 1] * v_squared) * 0.5 * (r_k_next[irazdel + 2] + r_k_next[irazdel + 1]);


                v_squared = 0.5 * (v_k_next[cnt_s - 1] * v_k_next[cnt_s - 1] + v_k_next[cnt_s - 2] * v_k_next[cnt_s - 2]);
                p_k_next[cnt_s - 2] = 1 / sigma * (2 * left / (r_k_next[cnt_s - 1] + r_k_next[cnt_s - 2]) - 0.5 * rho_k_next[cnt_s - 2] * v_squared - (1 - sigma) * (p_j_prev[cnt_s - 2] + w_j_prev[cnt_s - 2])) - w_k_next[cnt_s - 2];
                /*if (isnan(p_k_next[cnt_s - 2]) || isinf(p_k_next[cnt_s - 2]) || abs(p_k_next[cnt_s - 2]) > 1e5) {
                    cout << "stroka 303 is none, " << v_squared << "\n";
                }
                if (abs(r_k_next[cnt_s - 1] + r_k_next[cnt_s - 2]) < 1e-10) {
                    cout << "279 stroka\n";
                }*/
            }
            else {
                p_k_next[cnt_s - 2] = 1 / sigma * (((1 - sigma) * (p_j_prev[irazdel + 1] + w_j_prev[irazdel + 1]) + sigma * (p_k_prev[irazdel + 1] + w_k_prev[irazdel + 1])) * (r_k_next[irazdel + 1] + r_k_next[irazdel + 2]) / (r_k_next[cnt_s - 1] + r_k_next[cnt_s - 2]) - (1 - sigma) * (p_j_prev[cnt_s - 2] + w_j_prev[cnt_s - 2])) - w_k_next[cnt_s - 2];
            }


            for (int i = cnt_s - 3; i >= irazdel; i--) {
                R_next = ((r_k_next[i + 1]) * (r_k_next[i + 1]) + (r_k_next[i + 1] * r_j_prev[i + 1]) + (r_j_prev[i + 1] * r_j_prev[i + 1])) / 3.0;
                p_k_next[i] = h / sigma * ((v_k_next[i + 1] - v_j_prev[i + 1]) / (tau * R_next) + (1 - sigma) * (p_j_prev[i + 1] - p_j_prev[i]) / h) + p_k_next[i + 1] + w_k_next[i + 1] - w_k_next[i];

                /*if (isnan(p_k_next[i]) || isinf(p_k_next[i]) || abs(p_k_next[i]) > 1e5) {
                    cout << "stroka 318 is none\n";
                }
                if (abs(R_next) < 1e-5) {
                    cout << "291 stroka\n";
                }*/
            }

            cout << "iter = " << iter << endl;
            
            cout << "rho: ";
            Print(rho_k_next);
            cout << endl;
            cout << "p: ";
            Print(p_k_next);
            cout << endl;
            cout << "energy: ";
            Print(energy_k_next);
            cout << endl;

            cout << "v: ";
            Print(v_k_next);

            cout << endl;
            cout << "r: ";
            Print(r_k_next);

            cout << endl;
            cout << "w: ";
            Print(w_k_next);
            cout << endl;

            rho_k_prev.swap(rho_k_next);
            p_k_prev.swap(p_k_next);
            energy_k_prev.swap(energy_k_next);
            v_k_prev.swap(v_k_next);
            r_k_prev.swap(r_k_next);
            w_k_prev.swap(w_k_next);

            iter++;

            if (History == 1) {
                rho.push_back(rho_k_prev);
                p.push_back(p_k_prev);
                energy.push_back(energy_k_prev);
                v.push_back(v_k_prev);
                r.push_back(r_k_prev);
            }
        }

        rho_k_prev.swap(rho_j_prev);
        p_k_prev.swap(p_j_prev);
        energy_k_prev.swap(energy_j_prev);
        v_k_prev.swap(v_j_prev);
        r_k_prev.swap(r_j_prev);
        w_k_prev.swap(w_j_prev);


        /*if (History == 1) {
            rho.push_back(rho_j_prev);
            p.push_back(p_j_prev);
            energy.push_back(energy_j_prev);
            v.push_back(v_j_prev);
            r.push_back(r_j_prev);
        }*/
    }

    if (History == 1) {
        writeTableToFile(rho, "rho.txt");
        writeTableToFile(p, "pressure.txt");
        writeTableToFile(energy, "energy.txt");
        writeTableToFile(v, "velocity.txt");
        writeTableToFile(r, "r.txt");

    }
}



void HydroGuGalaninSigmazero(unordered_map<string, double>& params, unordered_map<string, function<double(double)>> fun_gas,
    unordered_map<string, function<double(double)>> fun_liq, double(&v_left)(double t)) {

    //params - это все параметры(колво узлов по s, t, Smax, Tmax, sigma, eps1, eps2)
    double debug = params["debug"], History = params["History"], cnt_s = params["cnt_s"], cnt_t = params["cnt_t"], Smax = params["Smax"], Tmax = params["Tmax"];
    double Gutype = params["Gutype"], sigma = params["sigma"], eps1 = params["eps1"], eps2 = params["eps2"], tau = Tmax / (cnt_t - 1), h = Smax / (cnt_s - 1);
    double quad_viscosity = params["viscosity"];
    vector<double> gridt = GenerateGrid(0, Tmax, cnt_t), grids = GenerateGrid(0, Smax, cnt_s);
    vector<double> rho_j_prev(cnt_s - 1), p_j_prev(cnt_s - 1), energy_j_prev(cnt_s - 1), v_j_prev(cnt_s), r_j_prev(cnt_s), w_j_prev(cnt_s-1);

    int irazdel = SearchIndexRazdela(grids, c_Srazdel);
    //Учтем Ну
    vector<vector<double>> rho{}, p{}, energy{}, v{}, r{};
    for (int i = 0; i <= irazdel - 1; i++) {
        rho_j_prev[i] = fun_gas["initial_rho_gas"](grids[i] + 0.5 * h);
        p_j_prev[i] = fun_gas["initial_p_gas"](grids[i] + 0.5 * h);
        energy_j_prev[i] = fun_gas["initial_energy_gas"](grids[i] + 0.5 * h);

        v_j_prev[i] = fun_gas["initial_v_gas"](grids[i]);
        r_j_prev[i] = fun_gas["initial_r_gas"](grids[i]);
    }

    for (int i = irazdel; i < cnt_s - 1; i++) {
        rho_j_prev[i] = fun_liq["initial_rho_liq"](grids[i] + 0.5 * h);
        p_j_prev[i] = fun_liq["initial_p_liq"](grids[i] + 0.5 * h);
        energy_j_prev[i] = fun_liq["initial_energy_liq"](grids[i] + 0.5 * h);

        v_j_prev[i] = fun_liq["initial_v_liq"](grids[i]);
        r_j_prev[i] = fun_liq["initial_r_liq"](grids[i]);
    }

    v_j_prev[cnt_s - 1] = fun_liq["initial_v_liq"](grids[cnt_s - 1]);
    r_j_prev[cnt_s - 1] = fun_liq["initial_r_liq"](grids[cnt_s - 1]);


    //Print(r_j_prev);
    // учтем гу

    v_j_prev[0] = v_left(0);
    for (int i = 0; i < cnt_s - 1; i++) {
        if (quad_viscosity != 1) {
            if ((v_j_prev[i + 1] - v_j_prev[i]) < 0) {
                w_j_prev[i] = -(v_j_prev[i + 1] - v_j_prev[i]) * nu * rho_j_prev[i];
            }
            else {
                w_j_prev[i] = 0;
            }
        }

        else {
            if ((v_j_prev[i + 1] - v_j_prev[i]) < 0) {
                w_j_prev[i] = (v_j_prev[i + 1] - v_j_prev[i]) * (v_j_prev[i + 1] - v_j_prev[i]) * mu * rho_j_prev[i];
            }
            else {
                w_j_prev[i] = 0;
            }

        }

    }

    if (History == 1) {
        rho.push_back(rho_j_prev);
        p.push_back(p_j_prev);
        energy.push_back(energy_j_prev);
        v.push_back(v_j_prev);
        r.push_back(r_j_prev);



    }

    vector<double> rho_j_next(cnt_s - 1, 1e9), p_j_next(cnt_s - 1, 1e9), energy_j_next(cnt_s - 1, 1e9), v_j_next(cnt_s, 1e9), r_j_next(cnt_s, 1e9), w_j_next(cnt_s-1, 1e9);
    double R, R_prev, R_next, p_weighted, v_half_prev, v_half_next, left, v_squared;
    int iter = 0;
    for (int j = 1; j < cnt_t; j++) {

        // Gaz 
        v_j_next[0] = v_left(gridt[j]);
        r_j_next[0] = r_j_prev[0] + tau * (v_j_prev[0] + v_j_next[0]) * 0.5;

        for (int i = 1; i <= irazdel; i++) {
            v_j_next[i] = v_j_prev[i] - tau * (r_j_prev[i] * r_j_prev[i]) * (p_j_prev[i] - p_j_prev[i - 1] + w_j_prev[i] - w_j_prev[i - 1]) / h;
            r_j_next[i] = r_j_prev[i] + tau * (v_j_prev[i] + v_j_next[i]) * 0.5;
        }


        v_j_next[irazdel] = v_j_next[irazdel - 1];
        r_j_next[irazdel] = r_j_prev[irazdel] + tau * (v_j_prev[irazdel] + v_j_next[irazdel]) * 0.5;




        for (int i = 0; i < irazdel; i++) {
            rho_j_next[i] = 3 * h / (pow(r_j_next[i + 1], 3) - pow(r_j_next[i], 3));
        }

        for (int i = 0; i < irazdel; i++) {
            energy_j_next[i] = energy_j_prev[i] - tau * (p_j_prev[i] + w_j_prev[i]) * (r_j_next[i + 1] * r_j_next[i + 1] * (0.5 * (v_j_next[i + 1] + v_j_prev[i + 1])) - r_j_next[i] * r_j_next[i] * (0.5 * (v_j_next[i] + v_j_prev[i]))) / h;
            p_j_next[i] = (gamma - 1) * rho_j_next[i] * energy_j_next[i];
        }


        for (int i = 0; i <= irazdel; i++) {
            if (quad_viscosity != 1) {
                if ((v_j_next[i + 1] - v_j_next[i]) < 0) {
                    w_j_next[i] = -(v_j_next[i + 1] - v_j_next[i]) * nu * rho_j_next[i];
                }
                else {
                    w_j_next[i] = 0;
                }
            }

            else {


                if ((v_j_next[i + 1] - v_j_next[i]) < 0) {

                    w_j_next[i] = (v_j_next[i + 1] - v_j_next[i]) * (v_j_next[i + 1] - v_j_next[i]) * mu * rho_j_next[i];
                }
                else {
                    w_j_next[i] = 0;
                }

            }
        }


        // liq

        for (int i = irazdel + 1; i < cnt_s; i++) {
            v_j_next[i] = r_j_next[i - 1] * r_j_next[i - 1] * (v_j_next[i - 1] + v_j_prev[i - 1]) / (r_j_prev[i] * r_j_prev[i]) - v_j_prev[i];
            r_j_next[i] = r_j_prev[i] + tau * (v_j_prev[i] + v_j_next[i]) * 0.5;
        }

        for (int i = irazdel; i < cnt_s-1; i++) {
            if (quad_viscosity != 1) {
                if ((v_j_next[i + 1] - v_j_next[i]) < 0) {
                    w_j_next[i] = -(v_j_next[i + 1] - v_j_next[i]) * nu * rho_j_next[i];
                }
                else {
                    w_j_next[i] = 0;
                }
            }

            else {


                if ((v_j_next[i + 1] - v_j_next[i]) < 0) {

                    w_j_next[i] = (v_j_next[i + 1] - v_j_next[i]) * (v_j_next[i + 1] - v_j_next[i]) * mu * rho_j_next[i];
                }
                else {
                    w_j_next[i] = 0;
                }

            }
        }

        for (int i = irazdel; i < cnt_s - 1; i++) {
            rho_j_next[i] = rho_j_prev[i];
            energy_j_next[i] = energy_j_prev[i];
        }

        if (Gutype == 1) {
            p_j_next[cnt_s - 2] = (p_j_prev[irazdel + 1] + w_j_prev[irazdel + 1] + 0.5 * rho_j_next[irazdel + 1] * 0.5 * (pow(v_j_next[irazdel + 1], 2) + pow(v_j_next[irazdel + 2], 2))) * 0.5 * (r_j_next[irazdel + 1] + r_j_next[irazdel + 2]) / (0.5 * (r_j_next[cnt_s - 1] + r_j_next[cnt_s - 2])) - 0.5 * rho_j_next[cnt_s - 2] * 0.5 * (pow(v_j_next[cnt_s - 1], 2) + pow(v_j_next[cnt_s - 2], 2)) - w_j_next[cnt_s - 2];

        }
        else {
            p_j_next[cnt_s - 2] = (p_j_prev[irazdel + 1] + w_j_prev[irazdel + 1]) * (r_j_next[irazdel + 1] + r_j_next[irazdel + 2]) / (r_j_next[cnt_s - 1] + r_j_next[cnt_s - 2]) - w_j_next[cnt_s - 2];
        }
        
        
        for (int i = cnt_s - 3; i >= irazdel; i--) {
            p_j_next[i] = p_j_next[i + 1] + w_j_next[i + 1] - w_j_next[i] + h * (v_j_next[i + 1] - v_j_prev[i + 1]) / (tau * r_j_next[i + 1] * r_j_next[i + 1]);
        }

        rho_j_prev.swap(rho_j_next);
        p_j_prev.swap(p_j_next);
        energy_j_prev.swap(energy_j_next);
        v_j_prev.swap(v_j_next);
        r_j_prev.swap(r_j_next);
        w_j_prev.swap(w_j_next);


        cout << "rho: ";
        Print(rho_j_prev);
        cout << endl;
        cout << "p: ";
        Print(p_j_prev);
        cout << endl;
        cout << "energy: ";
        Print(energy_j_prev);
        cout << endl;

        cout << "v: ";
        Print(v_j_prev);

        cout << endl;
        cout << "r: ";
        cout << endl;
        Print(r_j_prev);

        /*cout << endl;
        cout << "w: ";
        Print(w_j_next);
        cout << endl;*/


        if (History == 1) {
            rho.push_back(rho_j_prev);
            p.push_back(p_j_prev);
            energy.push_back(energy_j_prev);                            
            v.push_back(v_j_prev);
            r.push_back(r_j_prev);
        }
    }

    if (History == 1) {
        writeTableToFile(rho, "rho.txt");
        writeTableToFile(p, "pressure.txt");
        writeTableToFile(energy, "energy.txt");
        writeTableToFile(v, "velocity.txt");
        writeTableToFile(r, "r.txt");

    }
}


int main()
{
    unordered_map<string, double> params = { {"viscosity",1}, {"cnt_s", 9}, {"cnt_t", 301.0}, {"Smax", 8.0}, {"Tmax", 6}, {"sigma", 0.5}, {"eps1", 1e-5}, {"eps2", 1e-12},
        {"History", 1}, {"Gutype", 1}, {"debug", 0} };
    unordered_map<string, function<double(double)>> fun_gas = { {"initial_rho_gas", initial_rho_gas}, {"initial_p_gas", initial_p_gas},
        {"initial_energy_gas", initial_energy_gas}, {"initial_v_gas", initial_v_gas}, {"initial_r_gas", initial_r_gas} };

    unordered_map<string, function<double(double)>> fun_liq = { {"initial_rho_liq", initial_rho_liq}, {"initial_p_liq", initial_p_liq},
        {"initial_energy_liq", initial_energy_liq}, {"initial_v_liq", initial_v_liq}, {"initial_r_liq", initial_r_liq} };

    HydroGuGalanin(params, fun_gas, fun_liq, v_left);
    //HydroGuGalaninSigmazero(params, fun_gas, fun_liq, v_left);
}

