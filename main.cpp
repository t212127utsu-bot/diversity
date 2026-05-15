#include <iostream>
#include <vector>
#include <iomanip>
#include <fstream>
#include <string>
#include <cmath>

#include "simulation.hpp"

using namespace std;

int main(int argc, char* argv[]) {
    int K_under;
    int n_bit_under;
    double EbN0_dB_under;
    long long trials_under;

    // コマンドライン引数がある場合はそれを使用、ない場合は入力を促す
    if (argc >= 5) {
        K_under = stoi(argv[1]);
        n_bit_under = stoi(argv[2]);
        EbN0_dB_under = stod(argv[3]);
        trials_under = stoll(argv[4]);
    } else {
        cout << "K (Dimension, e.g., 2) : "; cin >> K_under;
        cout << "n_bit (M-PAM: M=2^n_bit) : "; cin >> n_bit_under;
        cout << "Eb/N0 [dB] : "; cin >> EbN0_dB_under;
        cout << "Trials : "; cin >> trials_under;
    }

    string filename_under = "result_sweep_K" + to_string(K_under) + "_M" + to_string((int)pow(2, n_bit_under)) + "_EbN0" + to_string((int)EbN0_dB_under) + ".csv";
    ofstream ofs_under(filename_under, ios::out | ios::trunc);
    if (!ofs_under) { cerr << "Error: Could not open file " << filename_under << endl; return 1; }

    ofs_under << "theta,BER" << endl;
    
    cout << "\n--- SSD Parameter Sweep ---" << endl;
    cout << "K     : " << K_under << endl;
    cout << "M     : " << (int)pow(2, n_bit_under) << " (n_bit=" << n_bit_under << ")" << endl;
    cout << "Eb/N0 : " << EbN0_dB_under << " [dB]" << endl;
    cout << "Trials: " << trials_under << endl;
    cout << "----------------------------------------" << endl;
    cout << " theta [deg] |     BER" << endl;
    cout << "-------------|--------------------------" << endl;

    // 0度から45度まで5度刻みでスイープ
    for (double theta_deg_under = 0.0; theta_deg_under <= 45.1; theta_deg_under += 5.0) {
        double ber_result_under = run_simulation(EbN0_dB_under, K_under, n_bit_under, theta_deg_under, trials_under);
        
        cout << fixed << setprecision(1) << setw(12) << theta_deg_under << " | " 
             << scientific << setprecision(8) << ber_result_under << endl;
        
        ofs_under << fixed << setprecision(1) << theta_deg_under << "," 
                  << scientific << setprecision(8) << ber_result_under << endl;
    }

    ofs_under.close();
    cout << "----------------------------------------" << endl;
    cout << "Results saved to: " << filename_under << endl;

    return 0;
}
