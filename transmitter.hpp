#ifndef TRANSMITTER_HPP
#define TRANSMITTER_HPP

#include <vector>
#include <complex>

class Transmitter {
public:
    Transmitter(int n_bit);
    std::complex<double> get_symbol(int index, int L) const;
    int get_M() const { return M; }

private:
    int n_bit;
    int M;
    std::vector<std::complex<double>> constellation;
    void generate_constellation();
};

#endif
