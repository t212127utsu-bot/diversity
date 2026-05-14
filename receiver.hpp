#ifndef RECEIVER_HPP
#define RECEIVER_HPP

#include <vector>
#include <complex>

class Receiver {
public:
    Receiver(int n_bit);
    int detect(std::complex<double> combined_signal, double h_sq_sum, int L) const;

private:
    int n_bit;
    int M;
    std::vector<std::complex<double>> constellation;
    void generate_constellation();
};

#endif
