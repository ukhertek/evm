/*
 * Лабораторная работа №8
 * Влияние кэш-памяти на время обработки массивов
 *
 * Программа обходит массив тремя способами (прямой, обратный, случайный)
 * и для каждого размера массива измеряет, сколько тактов процессора
 * в среднем уходит на чтение ОДНОГО элемента.
 *
 * Результат выводится на экран таблицей и сохраняется в файл results.csv
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <x86intrin.h>      /* для __rdtsc() */

#ifdef _WIN32
#include <windows.h>
#endif

/* ---------- Настройки теста ---------- */

#define MIN_SIZE_KB   1          /* начальный размер массива, КБ  */
#define MAX_SIZE_KB   32768      /* конечный размер массива, КБ (32 МБ) */
#define STEP          1.25       /* во сколько раз растёт размер на каждом шаге */
#define TOTAL_READS   8000000    /* сколько всего чтений делаем для каждого размера */
#define REPEATS       3          /* сколько раз повторяем замер (берём минимум) */

/* Результат обхода пишем сюда. volatile нужен, чтобы компилятор
   не выбросил циклы обхода как «бесполезные». */
volatile int result_sink;

/* ---------- Свой генератор случайных чисел ---------- */
/* Стандартный rand() в Windows выдаёт числа только до 32767,
   этого мало для больших массивов, поэтому берём xorshift64. */

static uint64_t seed = 88172645463325252ULL;

static uint64_t my_random(void)
{
    seed ^= seed << 13;
    seed ^= seed >> 7;
    seed ^= seed << 17;
    return seed;
}

/* ---------- Заполнение массива ---------- */
/* В каждой ячейке лежит НОМЕР СЛЕДУЮЩЕЙ ячейки, которую надо прочитать.
   Так обход превращается в простой цикл:  k = arr[k]  */

/* Прямой обход: 0 -> 1 -> 2 -> ... -> n-1 -> 0 */
void fill_forward(int *arr, int n)
{
    for (int i = 0; i < n; i++)
        arr[i] = i + 1;
    arr[n - 1] = 0;             /* замыкаем цепочку в кольцо */
}

/* Обратный обход: 0 -> n-1 -> n-2 -> ... -> 1 -> 0 */
void fill_backward(int *arr, int n)
{
    for (int i = 1; i < n; i++)
        arr[i] = i - 1;
    arr[0] = n - 1;             /* замыкаем цепочку в кольцо */
}

/* Случайный обход.
   1) Делаем случайную перестановку чисел 0..n-1 (в массиве order).
   2) Связываем ячейки в цепочку в порядке этой перестановки.
   Так гарантируется ОДИН цикл, который проходит через все элементы. */
void fill_random(int *arr, int n, int *order)
{
    for (int i = 0; i < n; i++)
        order[i] = i;

    /* перемешивание Фишера-Йейтса */
    for (int i = n - 1; i > 0; i--) {
        int j = (int)(my_random() % (uint64_t)(i + 1));
        int tmp = order[i];
        order[i] = order[j];
        order[j] = tmp;
    }

    /* из ячейки order[i] переходим в ячейку order[i+1] */
    for (int i = 0; i < n; i++)
        arr[order[i]] = order[(i + 1) % n];
}

/* ---------- Измерение времени ---------- */
/* Возвращает среднее число тактов на чтение одного элемента. */
double measure(int *arr, int n)
{
    long long passes = TOTAL_READS / n;     /* K - сколько раз обходим массив */
    if (passes < 1)
        passes = 1;
    long long steps = (long long)n * passes;

    double best = 1e30;                     /* лучший (минимальный) результат */

    for (int r = 0; r < REPEATS; r++) {
        int k = 0;

        /* один холостой обход, чтобы «прогреть» кэш */
        for (int i = 0; i < n; i++)
            k = arr[k];
        result_sink = k;

        /* сам замер */
        k = 0;
        uint64_t start = __rdtsc();
        for (long long i = 0; i < steps; i++)
            k = arr[k];
        uint64_t end = __rdtsc();
        result_sink = k;

        double ticks_per_element = (double)(end - start) / (double)steps;
        if (ticks_per_element < best)
            best = ticks_per_element;
    }
    return best;
}

/* ---------- Вывод числа с запятой (для русского Excel) ---------- */
void print_comma(FILE *f, double value)
{
    char text[32];
    snprintf(text, sizeof(text), "%.2f", value);
    for (char *c = text; *c != '\0'; c++)
        if (*c == '.')
            *c = ',';
    fputs(text, f);
}

int main(void)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);                        /* чтобы русский текст не искажался */
    SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
    SetThreadAffinityMask(GetCurrentThread(), 1);       /* работаем на одном ядре */
#endif

    int max_n = MAX_SIZE_KB * 1024 / (int)sizeof(int);
    int *arr   = (int *)malloc((size_t)max_n * sizeof(int));
    int *order = (int *)malloc((size_t)max_n * sizeof(int));
    if (arr == NULL || order == NULL) {
        printf("Не хватает памяти\n");
        return 1;
    }

    FILE *csv = fopen("results.csv", "w");
    if (csv == NULL) {
        printf("Не удалось создать results.csv\n");
        return 1;
    }
    fputs("\xEF\xBB\xBF", csv);     /* метка UTF-8, чтобы Excel правильно показал русские буквы */
    fprintf(csv, "Размер массива (КБ);Прямой обход (такты);Обратный обход (такты);Случайный обход (такты)\n");

    printf("Измеряем среднее время чтения одного элемента массива (в тактах процессора).\n");
    printf("Это займёт несколько минут, окно не закрывайте.\n\n");
    printf("%16s | %10s | %10s | %10s\n", "Размер, КБ", "Прямой", "Обратный", "Случайный");
    printf("-----------------+------------+------------+-----------\n");

    for (double size_kb = MIN_SIZE_KB; size_kb <= MAX_SIZE_KB; size_kb *= STEP) {
        int n = (int)(size_kb * 1024 / sizeof(int));    /* число элементов */

        fill_forward(arr, n);
        double t_forward = measure(arr, n);

        fill_backward(arr, n);
        double t_backward = measure(arr, n);

        fill_random(arr, n, order);
        double t_random = measure(arr, n);

        printf("%16.1f | %10.2f | %10.2f | %10.2f\n", size_kb, t_forward, t_backward, t_random);

        print_comma(csv, size_kb);   fputc(';', csv);
        print_comma(csv, t_forward); fputc(';', csv);
        print_comma(csv, t_backward);fputc(';', csv);
        print_comma(csv, t_random);  fputc('\n', csv);
        fflush(csv);
    }

    fclose(csv);
    free(arr);
    free(order);

    printf("\nГотово! Результаты сохранены в файл results.csv\n");
    return 0;
}
