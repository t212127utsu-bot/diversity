#include "utils.hpp"

namespace Utils {
    int hamming_distance(int a, int b) {
        int diff = a ^ b;
        int count = 0;
        while (diff > 0) {
            if (diff & 1) count++;
            diff >>= 1;
        }
        return count;
    }
}
