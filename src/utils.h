#pragma once

#include <cstdint>
#include <iostream>
#include <string>
#include <algorithm>
#include <cctype>

/**
 * @brief Вычисляет произведение двух чисел по модулю с защитой от переполнения.
 *
 * Использует 128-битную арифметику (__int128), если она поддерживается компилятором,
 * иначе использует алгоритм быстрого сложения и удвоения.
 *
 * @param a   Первый множитель.
 * @param b   Второй множитель.
 * @param mod Модуль.
 * @return Результат (a * b) % mod.
 */
inline uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t mod) {
    if (mod == 0) return 0;
#ifdef __SIZEOF_INT128__
    __int128 res = (__int128)a * b;
    return static_cast<uint64_t>(res % mod);
#else
    uint64_t result = 0;
    a %= mod;
    while (b > 0) {
        if (b & 1) {
            result = (result + a) % mod;
        }
        a = (a << 1) % mod;
        b >>= 1;
    }
    return result;
#endif
}

/**
 * @brief Вычисляет возведение в степень по модулю.
 *
 * Использует метод быстрого возведения в степень.
 *
 * @param base Основание.
 * @param exp  Показатель степени.
 * @param mod  Модуль.
 * @return Результат (base ^ exp) % mod.
 */
inline uint64_t pow_mod(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) {
            result = mul_mod(result, base, mod);
        }
        base = mul_mod(base, base, mod);
        exp >>= 1;
    }
    return result;
}

/**
 * @brief Проверка числа на простот trial division методом.
 *
 * @param n Проверяемое число.
 * @return true, если число простое; false в противном случае.
 */
inline bool is_prime_simple(uint64_t n) {
    if (n <= 1) return false;
    if (n <= 3) return true;
    if (n % 2 == 0 || n % 3 == 0) return false;
    for (uint64_t i = 5; i * i <= n; i += 6) {
        if (n % i == 0 || n % (i + 2) == 0) {
            return false;
        }
    }
    return true;
}
