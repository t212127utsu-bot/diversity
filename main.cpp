#include <iostream>
#include <vector>
#include <iomanip>
#include <fstream>
#include <string>
#include <random>

#include "simulation.hpp"
#include "theory.hpp"

using namespace std;

int main() {
    int MODE, L, n_bit;
    long long trials = 0;
    cout << "MODE? (Sim:0, Theory:1) : "; cin >> MODE;
    cout << "L (Diversity) : "; cin >> L;
    cout << "n_bit (BPSK:1, 4QAM:2, 16QAM:4) : "; cin >> n_bit;
    if (MODE == 0) { cout << "Trials : "; cin >> trials; }

    string modName = (n_bit == 1) ? "BPSK" : (n_bit == 2) ? "4QAM" : "16QAM";
    string filename = ((MODE == 1) ? "theory_" : "sim_") + modName + "_L" + to_string(L) + ".csv";

    ofstream ofs(filename, ios::out | ios::trunc);
    if (!ofs) { cerr << "Error opening file!" << endl; return 1; }

    cout << "\nEb/N0[dB], Result_BER" << endl;
    cout << "----------------------------------------" << endl;
    ofs << "Eb/N0[dB],Result_BER" << endl;
    cout << fixed << setprecision(8);

    for (double db = 0.0; db <= 20.0; db += 1.0) {
        double result = (MODE == 1) ? Theory::get_BER(db, L, n_bit) : run_simulation(db, L, n_bit, trials);
        cout << setw(8) << (int)db << "    , " << result << endl;
        ofs << db << "," << result << endl;
        ofs.flush();
    }

    ofs.close();
    cout << "----------------------------------------" << endl;
    cout << "Saved: " << filename << endl;
    return 0;
}
