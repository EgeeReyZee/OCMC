#include <stdio.h>
#include <stdint.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#endif

#define WIDTH 7
#define POLY 0xBBu
#define MASK ((1u << WIDTH) - 1u)
#define N31 31
#define N250 250
#define MAXLEN (N250 + WIDTH)
#define TRIALS 20000

static uint32_t rng_state;

static void rng_seed(uint32_t s)
{
    rng_state = s;
}

static uint32_t rng_next(void)
{
    rng_state = rng_state * 1664525u + 1013904223u;
    return rng_state;
}

static void fill_random_bits(uint8_t *bits, int n, uint32_t seed)
{
    rng_seed(seed);
    for (int i = 0; i < n; ++i)
        bits[i] = (uint8_t)((rng_next() >> 31) & 1u);
}

static uint8_t crc_step(uint8_t r, uint8_t bit)
{
    uint8_t top = (uint8_t)((r >> (WIDTH - 1)) & 1u);
    r = (uint8_t)(((r << 1) | bit) & MASK);
    if (top)
        r ^= (uint8_t)(POLY & MASK);
    return r;
}

static uint8_t crc_bits(const uint8_t *bits, int n)
{
    uint8_t r = 0;
    for (int i = 0; i < n; ++i)
        r = crc_step(r, bits[i]);
    return r;
}

static uint8_t crc_tx(const uint8_t *data, int n)
{
    uint8_t r = 0;
    for (int i = 0; i < n; ++i)
        r = crc_step(r, data[i]);
    for (int i = 0; i < WIDTH; ++i)
        r = crc_step(r, 0);
    return r;
}

static void crc_to_bits(uint8_t crc, uint8_t *out)
{
    for (int i = 0; i < WIDTH; ++i)
        out[i] = (uint8_t)((crc >> (WIDTH - 1 - i)) & 1u);
}

static void build_codeword(const uint8_t *data, int n, uint8_t *cw)
{
    memcpy(cw, data, (size_t)n);
    crc_to_bits(crc_tx(data, n), cw + n);
}

static int check_codeword(const uint8_t *cw, int n)
{
    return crc_bits(cw, n) == 0;
}

static void print_binary(uint32_t v, int width)
{
    for (int i = width - 1; i >= 0; --i)
        putchar(((v >> i) & 1u) ? '1' : '0');
}

static void print_bits(const char *label, const uint8_t *bits, int n)
{
    printf("%s", label);
    for (int i = 0; i < n; ++i)
        putchar(bits[i] ? '1' : '0');
    printf("\n");
}

static void print_block(const uint8_t *bits, int from, int to)
{
    for (int i = from; i <= to; ++i)
        putchar(bits[i] ? '1' : '0');
}

int main(void)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
#endif

    uint8_t data31[N31];
    uint8_t cw31[N31 + WIDTH];
    uint8_t err31[N31 + WIDTH];
    uint8_t data250[N250];
    uint8_t cw250[MAXLEN];
    uint8_t err250[MAXLEN];

    printf("============================================================"
           "==========\n");
    printf(" Лабораторная работа N5. Циклический избыточный код (CRC)\n");
    printf(" Группа ИКС-433, вариант 11\n");
    printf("============================================================"
           "==========\n");
    printf(" N = 20 + 11 = 31 бит\n");
    printf(" G(x) = x^7 + x^5 + x^4 + x^3 + x + 1\n");
    printf(" G = 10111011 = 0x%02X, степень r = %d, длина CRC = %d"
           " бит\n", POLY, WIDTH, WIDTH);
    printf("------------------------------------------------------------"
           "----------\n");

    fill_random_bits(data31, N31, 11u);
    uint8_t crc31 = crc_tx(data31, N31);
    build_codeword(data31, N31, cw31);

    printf(" Передатчик, N = %d:\n", N31);
    print_bits(" Данные (31 бит): ", data31, N31);
    printf(" CRC (7 бит):      ");
    print_binary(crc31, WIDTH);
    printf(" (%u)\n", crc31);
    print_bits(" Пакет (38 бит):   ", cw31, N31 + WIDTH);
    printf(" Приемник: остаток от деления пакета на G = ");
    print_binary(crc_bits(cw31, N31 + WIDTH), WIDTH);
    printf(" -> %s\n",
           check_codeword(cw31, N31 + WIDTH) ? "ошибок нет" : "ошибка");

    memcpy(err31, cw31, sizeof(cw31));
    err31[5] ^= 1u;
    printf(" Приемник, искажен бит 5:\n");
    print_bits(" Принято:          ", err31, N31 + WIDTH);
    printf(" Остаток:          ");
    print_binary(crc_bits(err31, N31 + WIDTH), WIDTH);
    printf(" -> %s\n",
           crc_bits(err31, N31 + WIDTH) ? "ошибка обнаружена"
                                       : "ошибка не обнаружена");

    int det31 = 0, mis31 = 0;
    for (int pos = 0; pos < N31 + WIDTH; ++pos) {
        memcpy(err31, cw31, sizeof(cw31));
        err31[pos] ^= 1u;
        if (crc_bits(err31, N31 + WIDTH) != 0)
            ++det31;
        else
            ++mis31;
    }
    printf(" Одиночные ошибки (38 позиций): обнаружено %d, "
           "не обнаружено %d\n", det31, mis31);
    printf("------------------------------------------------------------"
           "----------\n");

    fill_random_bits(data250, N250, 11u);
    uint8_t crc250 = crc_tx(data250, N250);
    build_codeword(data250, N250, cw250);

    printf(" Передатчик, N = %d:\n", N250);
    printf(" Данные (250 бит, блоки по 50):\n");
    for (int i = 0; i < N250; i += 50) {
        int to = i + 49;
        if (to >= N250)
            to = N250 - 1;
        printf("  %3d-%3d: ", i, to);
        print_block(data250, i, to);
        printf("\n");
    }
    printf(" CRC (7 бит):      ");
    print_binary(crc250, WIDTH);
    printf(" (%u)\n", crc250);
    printf(" Пакет: данные + CRC, всего %d бит\n", N250 + WIDTH);
    printf(" Приемник: остаток = ");
    print_binary(crc_bits(cw250, N250 + WIDTH), WIDTH);
    printf(" -> %s\n",
           check_codeword(cw250, N250 + WIDTH) ? "ошибок нет" : "ошибка");

    memcpy(err250, cw250, sizeof(cw250));
    err250[123] ^= 1u;
    printf(" Приемник, искажен бит 123: остаток = ");
    print_binary(crc_bits(err250, N250 + WIDTH), WIDTH);
    printf(" -> %s\n",
           crc_bits(err250, N250 + WIDTH) ? "ошибка обнаружена"
                                         : "ошибка не обнаружена");
    printf("------------------------------------------------------------"
           "----------\n");

    int det = 0, mis = 0;
    int det_block[16] = {0};
    int mis_block[16] = {0};
    FILE *f1 = fopen("single_bit.csv", "w");
    if (f1)
        fprintf(f1, "pos,remainder\n");
    for (int pos = 0; pos < N250 + WIDTH; ++pos) {
        memcpy(err250, cw250, sizeof(cw250));
        err250[pos] ^= 1u;
        uint8_t r = crc_bits(err250, N250 + WIDTH);
        if (f1)
            fprintf(f1, "%d,%u\n", pos, r);
        if (r != 0) {
            ++det;
            ++det_block[pos / 32];
        } else {
            ++mis;
            ++mis_block[pos / 32];
        }
    }
    if (f1)
        fclose(f1);

    printf(" Цикл по одиночным ошибкам (%d позиций):\n", N250 + WIDTH);
    printf(" Обнаружено:     %d\n", det);
    printf(" Не обнаружено:  %d\n", mis);
    printf(" Позиции   | Обнаружено | Не обнаружено\n");
    printf(" ----------+------------+--------------\n");
    for (int b = 0; b * 32 < N250 + WIDTH; ++b) {
        int lo = b * 32;
        int hi = lo + 31;
        if (hi >= N250 + WIDTH)
            hi = N250 + WIDTH - 1;
        printf(" %3d-%3d   | %10d | %13d\n",
               lo, hi, det_block[b], mis_block[b]);
    }

    memcpy(err250, cw250, sizeof(cw250));
    err250[0] ^= 1u;
    err250[28] ^= 1u;
    uint8_t r28 = crc_bits(err250, N250 + WIDTH);
    printf(" Два бита (0 и 28): остаток = ");
    print_binary(r28, WIDTH);
    printf(" -> %s\n", r28 ? "ошибка обнаружена" : "ошибка не обнаружена");
    printf("------------------------------------------------------------"
           "----------\n");

    rng_seed(2026u);
    FILE *f2 = fopen("random_errors.csv", "w");
    if (f2)
        fprintf(f2, "k,missed,rate\n");
    printf(" Случайные ошибки кратности k (%d испытаний):\n", TRIALS);
    printf("  k | Пропущено | Вероятность\n");
    printf(" ---+-----------+------------\n");
    for (int k = 1; k <= 16; ++k) {
        int missed_trials = 0;
        for (int t = 0; t < TRIALS; ++t) {
            int chosen[16];
            int cnt = 0;
            memcpy(err250, cw250, sizeof(cw250));
            while (cnt < k) {
                int p = (int)(rng_next() % (N250 + WIDTH));
                int dup = 0;
                for (int j = 0; j < cnt; ++j) {
                    if (chosen[j] == p) {
                        dup = 1;
                        break;
                    }
                }
                if (!dup)
                    chosen[cnt++] = p;
            }
            for (int j = 0; j < k; ++j)
                err250[chosen[j]] ^= 1u;
            if (crc_bits(err250, N250 + WIDTH) == 0)
                ++missed_trials;
        }
        double rate = 100.0 * missed_trials / TRIALS;
        if (f2)
            fprintf(f2, "%d,%d,%.6f\n", k, missed_trials, rate);
        printf(" %2d | %9d | %8.4f%%\n", k, missed_trials, rate);
    }
    if (f2)
        fclose(f2);

    printf("============================================================"
           "==========\n");
    return 0;
}
