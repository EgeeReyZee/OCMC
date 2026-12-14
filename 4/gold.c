#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#ifdef _WIN32
#include <windows.h>
#endif

#define M      5
#define N      ((1 << M) - 1)
#define MAXP   1024

#define TAP_X3_5  0x05u
#define TAP_X4_5  0x03u
#define TAP_Y2_5  0x09u

static int lfsr_step(int state, unsigned taps)
{
    unsigned fb = 0, m = state & taps;
    while (m) { fb ^= (m & 1u); m >>= 1; }
    return (int)((state >> 1) | (fb << (M - 1)));
}

static int lfsr_period(int seed, unsigned taps)
{
    int s = seed;
    for (int k = 1; k <= MAXP; ++k) {
        s = lfsr_step(s, taps);
        if (s == seed) return k;
    }
    return -1;
}

static void mseq(int seed, unsigned taps, int *out, int n)
{
    int s = seed;
    for (int i = 0; i < n; ++i) {
        out[i] = s & 1;
        s = lfsr_step(s, taps);
    }
}

static double corr_norm(const int *a, const int *b, int n, int lag)
{
    double acc = 0.0;
    for (int i = 0; i < n; ++i) {
        double sa = 2.0 * a[i] - 1.0;
        double sb = 2.0 * b[(i + lag) % n] - 1.0;
        acc += sa * sb;
    }
    return acc / n;
}

static void print_bits(const char *name, const int *v, int n)
{
    printf("%s", name);
    for (int i = 0; i < n; ++i) putchar('0' + v[i]);
    printf("\n");
}

static int ones(const int *v, int n)
{
    int s = 0;
    for (int i = 0; i < n; ++i) s += v[i];
    return s;
}

static void to_bin5(int num, char *buf)
{
    for (int i = 0; i < M; ++i) buf[i] = (char)('0' + ((num >> (M - 1 - i)) & 1));
    buf[M] = '\0';
}

int main(int argc, char **argv)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    int num = (argc > 1) ? atoi(argv[1]) : 11;
    if (num < 1 || num > 24) {
        fprintf(stderr, "Номер в журнале должен быть в диапазоне 1..24\n");
        return 1;
    }

    int sx = num;
    int sy = num + 7;
    int sx2 = num + 1;
    int sy2 = num + 2;

    char bx[M + 1], by[M + 1], bx2[M + 1], by2[M + 1];
    to_bin5(sx, bx); to_bin5(sy, by);
    to_bin5(sx2, bx2); to_bin5(sy2, by2);

    int x[N], y[N], g1[N], x2[N], y2[N], g2[N];

    printf("======================================================================\n");
    printf(" Лабораторная работа N4. Коды Голда: АКФ и ВКФ\n");
    printf(" Группа ИКС-433 (нечётный вариант, схема рис. 4.5)\n");
    printf("======================================================================\n");
    printf(" Номер в журнале N = %d\n", num);
    printf(" X-регистр: seed x = %s (%2d), отводы x3,x5 -> x^5+x^3+1\n", bx, sx);
    printf(" Y-регистр: seed y = %s (%2d), отводы y2,y5 -> y^5+y^2+1\n", by, sy);
    printf(" Вторая пара: x' = %s (%2d), y' = %s (%2d)\n", bx2, sx2, by2, sy2);
    printf("----------------------------------------------------------------------\n");

    printf(" Проверка периодов регистров (m-последовательность должна иметь\n");
    printf(" период 2^5-1 = 31):\n");
    int p_lit = lfsr_period(sx, TAP_X4_5);
    int p_x   = lfsr_period(sx, TAP_X3_5);
    int p_y   = lfsr_period(sy, TAP_Y2_5);
    printf("   X по рис. 4.5 (отводы x4,x5): период %d  <-- не m-последовательность\n", p_lit);
    printf("   X принятый     (отводы x3,x5): период %d\n", p_x);
    printf("   Y по рис. 4.5 (отводы y2,y5): период %d\n", p_y);
    printf("----------------------------------------------------------------------\n");

    mseq(sx, TAP_X3_5, x, N);
    mseq(sy, TAP_Y2_5, y, N);
    mseq(sx2, TAP_X3_5, x2, N);
    mseq(sy2, TAP_Y2_5, y2, N);
    for (int i = 0; i < N; ++i) g1[i] = x[i] ^ y[i];
    for (int i = 0; i < N; ++i) g2[i] = x2[i] ^ y2[i];

    print_bits(" X: ", x, N);
    print_bits(" Y: ", y, N);
    print_bits(" G1 = X xor Y: ", g1, N);
    printf(" Единиц в G1: %d, нулей: %d (сбалансированность)\n", ones(g1, N), N - ones(g1, N));
    printf("----------------------------------------------------------------------\n");

    printf(" Таблица состояний регистров при формировании G1:\n");
    printf("  Такт |  x1 x2 x3 x4 x5 |  y1 y2 y3 y4 y5 | x | y | G\n");
    printf("  -----+-----------------+-----------------+---+---+---\n");
    int sxs = sx, sys = sy;
    for (int i = 0; i < N; ++i) {
        printf("  %4d | ", i + 1);
        for (int b = M - 1; b >= 0; --b) printf("  %d", (sxs >> b) & 1);
        printf(" |");
        for (int b = M - 1; b >= 0; --b) printf("  %d", (sys >> b) & 1);
        printf(" | %d | %d | %d\n", sxs & 1, sys & 1, g1[i]);
        sxs = lfsr_step(sxs, TAP_X3_5);
        sys = lfsr_step(sys, TAP_Y2_5);
    }
    printf("----------------------------------------------------------------------\n");

    printf(" Автокорреляция G1 (циклический сдвиг влево на lag позиций):\n");
    printf("  Сдвиг | Сдвинутая последовательность          | Совп. | Несовп. |   R\n");
    printf("  ------+----------------------------------------+-------+---------+---------\n");
    double ac_min = 2.0, ac_max = -2.0, ac_sum = 0.0;
    for (int lag = 0; lag < N; ++lag) {
        int match = 0;
        printf("  %5d | ", lag);
        for (int i = 0; i < N; ++i) {
            int bit = g1[(i + lag) % N];
            putchar('0' + bit);
            match += (bit == g1[i]);
        }
        double r = corr_norm(g1, g1, N, lag);
        printf(" | %5d | %7d | %+8.4f\n", match, N - match, r);
        if (lag > 0) {
            if (r < ac_min) ac_min = r;
            if (r > ac_max) ac_max = r;
            ac_sum += r;
        }
    }
    printf("  ------+----------------------------------------+-------+---------+---------\n");
    printf("  R(0) = %+.4f\n", corr_norm(g1, g1, N, 0));
    printf("  Боковые лепестки АКФ: min = %+.4f, max = %+.4f, среднее = %+.4f\n",
           ac_min, ac_max, ac_sum / (N - 1));
    printf("  Уровень боковых лепестков: max |R| = %.4f (%.2f дБ)\n",
           (ac_max > -ac_min ? ac_max : -ac_min),
           20.0 * log10((ac_max > -ac_min ? ac_max : -ac_min)));
    printf("----------------------------------------------------------------------\n");

    print_bits(" G2 = X' xor Y': ", g2, N);
    printf(" Единиц в G2: %d, нулей: %d\n", ones(g2, N), N - ones(g2, N));
    printf(" Взаимная корреляция G1 и G2:\n");
    printf("  Сдвиг | Сдвинутая G2                          | Совп. | Несовп. |   R\n");
    printf("  ------+----------------------------------------+-------+---------+---------\n");
    double xc_min = 2.0, xc_max = -2.0, xc_sum = 0.0, xc_abs = 0.0;
    for (int lag = 0; lag < N; ++lag) {
        int match = 0;
        printf("  %5d | ", lag);
        for (int i = 0; i < N; ++i) {
            int bit = g2[(i + lag) % N];
            putchar('0' + bit);
            match += (bit == g1[i]);
        }
        double r = corr_norm(g1, g2, N, lag);
        printf(" | %5d | %7d | %+8.4f\n", match, N - match, r);
        if (r < xc_min) xc_min = r;
        if (r > xc_max) xc_max = r;
        if (fabs(r) > xc_abs) xc_abs = fabs(r);
        xc_sum += r;
    }
    printf("  ------+----------------------------------------+-------+---------+---------\n");
    printf("  R12(0) = %+.4f\n", corr_norm(g1, g2, N, 0));
    printf("  ВКФ: min = %+.4f, max = %+.4f, среднее = %+.4f, max |R| = %.4f\n",
           xc_min, xc_max, xc_sum / N, xc_abs);
    printf("======================================================================\n");

    return 0;
}
