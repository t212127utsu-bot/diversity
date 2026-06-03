#include <iostream>
#include <vector>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <cmath>

#include "simulation.hpp"

using namespace std;

int main() {
    int K_under = 3;
    int n_bit_under = 1; // M=2 (BPSK)
    double EbN0_dB_under = 25.0; // Es/N0 = 25dB
    long long trials_under = 1000000;

    vector<double> angles_under;
    for (double th_under = 0.5; th_under <= 44.51; th_under += 0.5) {
        angles_under.push_back(th_under);
    }
    angles_under.push_back(24.095); // 理論最適角を追加
    sort(angles_under.begin(), angles_under.end());

    string filename_under = "sim_angle_sweep_k3_m2_25dB.csv";
    ofstream ofs_under(filename_under, ios::out | ios::trunc);
    if (!ofs_under) { cerr << "Error: Could not open file " << filename_under << endl; return 1; }

    ofs_under << "theta,BER_sim" << endl;
    
    cout << "\n--- SSD Simulation Sweep (K=3, M=2, Es/N0=25dB) ---" << endl;
    cout << " Trials: " << trials_under << endl;
    cout << "----------------------------------------------------" << endl;
    cout << " theta [deg] |     BER_sim" << endl;
    cout << "-------------|--------------------------------------" << endl;

    for (double theta_deg_under : angles_under) {
        double ber_result_under = run_simulation(EbN0_dB_under, K_under, n_bit_under, theta_deg_under, trials_under);
        
        ofs_under << fixed << setprecision(4) << theta_deg_under << "," 
                  << scientific << setprecision(8) << ber_result_under << endl;

        // 主要なポイントのみ表示
        if (fmod(theta_deg_under, 5.0) == 0 || theta_deg_under == 24.095 || theta_deg_under == 0.5) {
            cout << fixed << setprecision(3) << setw(12) << theta_deg_under << " | " 
                 << scientific << setprecision(8) << ber_result_under << endl;
        }
    }

    ofs_under.close();
    cout << "----------------------------------------------------" << endl;
    cout << "Simulation results saved to: " << filename_under << endl;

    return 0;
}
