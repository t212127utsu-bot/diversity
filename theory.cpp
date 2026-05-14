#include "theory.hpp"
#include <cmath>

namespace Theory {
    double combination(int n, int k) {
        if (k > n || k < 0) return 0;
        return std::tgamma(n + 1) / (std::tgamma(k + 1) * std::tgamma(n - k + 1));
    }

    double get_BER(double EbN0dB, int L, int n_bit) {
        double M = std::pow(2, n_bit);
        double EbN0_lin = std::pow(10.0, 0.1 * EbN0dB);
        
        double gamma_c = EbN0_lin / (double)L; 
        if(n_bit > 1) { 
            gamma_c = (3.0 * n_bit * EbN0_lin) / (2.0 * (M - 1.0) * (double)L);
        }
        
        double mu = std::sqrt(gamma_c / (1.0 + gamma_c));
        double ber_sum = 0;
        for(int l = 0; l < L; l++) {
            ber_sum += combination(L - 1 + l, l) * std::pow((1.0 + mu) / 2.0, l);
        }
        
        double coef = (n_bit == 1) ? 1.0 : (4.0 / n_bit) * (1.0 - 1.0 / std::sqrt(M));
        return coef * std::pow((1.0 - mu) / 2.0, L) * ber_sum;
    }
}
