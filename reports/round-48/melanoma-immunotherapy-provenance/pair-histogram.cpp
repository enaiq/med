// Stable direction contingency histogram for the 23 NR + 10 R author matrices.
// Input: native little-endian binary, uint32 n rows then each row 23+10 float64s.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    auto f = std::fopen(argv[1], "rb");
    if (!f) return 3;
    uint32_t n;
    if (std::fread(&n, sizeof(n), 1, f) != 1 || n < 2 || n > 100000) return 4;
    using G = std::array<double, 33>;
    using H = std::array<std::array<uint64_t, 11>, 24>;
    std::vector<G> x(n);
    if (std::fread(x.data(), sizeof(G), n, f) != n || std::fgetc(f) != EOF) return 5;
    std::fclose(f);
    H total{};
    #pragma omp parallel
    {
        H local{};
        #pragma omp for schedule(dynamic, 40)
        for (size_t i=0; i<n; ++i) {
            for (size_t j=i+1; j<n; ++j) {
                int gt=0, lt=0;
                #pragma omp simd reduction(+:gt,lt)
                for (int k=0; k<23; ++k) {
                    gt += (x[i][k] > x[j][k]);
                    lt += (x[i][k] < x[j][k]);
                }
                if (gt < 19 && lt < 19) continue;
                int rg=0;
                if (gt >= 19) {
                    #pragma omp simd reduction(+:rg)
                    for (int k=23; k<33; ++k) rg+=(x[i][k] > x[j][k]);
                    ++local[gt][rg];
                } else {
                    #pragma omp simd reduction(+:rg)
                    for (int k=23; k<33; ++k) rg+=(x[i][k] < x[j][k]);
                    ++local[lt][rg];
                }
            }
        }
        #pragma omp critical
        for (size_t i=0;i<24;++i) for (size_t j=0;j<11;++j) total[i][j]+=local[i][j];
    }
    for (size_t i=19;i<24;++i) for (size_t j=0;j<11;++j)
        std::printf("%zu,%zu,%llu\n",i,j,(unsigned long long)total[i][j]);
    return 0;
}
