#include "simulation.hpp"
#include "transmitter.hpp"
#include "channel.hpp"
#include "receiver.hpp"
#include "utils.hpp"
#include <complex>
#include <cmath>
#include <random>

double run_simulation(double EbN0dB, int L, int n_bit, long long trials) {
    Transmitter tx(n_bit);
    Channel channel;
    Receiver rx(n_bit);

    double EbN0_lin = std::pow(10.0, 0.1 * EbN0dB);
    double EsN0_lin = EbN0_lin * (double)n_bit;
    double sigma = std::sqrt(1.0 / (2.0 * EsN0_lin));

    std::mt19937 gen(std::random_device{}());
    std::uniform_int_distribution<int> sym_dist(0, tx.get_M() - 1);

    long long error_bits = 0;

    for (long long t = 0; t < trials; t++) {
        int tx_idx = sym_dist(gen);
        std::complex<double> s_val = tx.get_symbol(tx_idx, L);
        
        std::complex<double> z = 0;
        double h_sq_sum = 0;

        for (int l = 0; l < L; l++) {
            std::complex<double> h = channel.generate_fading();
            std::complex<double> y = channel.add_noise(h * s_val, sigma);
            
            // MRC合成
            z += std::conj(h) * y;
            h_sq_sum += std::norm(h);
        }

        int rx_idx = rx.detect(z, h_sq_sum, L);
        
        // ハミング距離を用いてビット誤り数を正確にカウント
        error_bits += Utils::hamming_distance(tx_idx, rx_idx);
    }

    return (double)error_bits / (trials * (double)n_bit);
}
