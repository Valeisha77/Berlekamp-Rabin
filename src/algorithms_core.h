#pragma once

#include "poly.h"
#include <vector>
#include <ostream>

/**
 * @brief Вычисляет вспомогательный полином H(x) для алгоритма факторизации.
 *
 * H(x) = (x + z)^((p-1)/2) mod f(x).
 *
 * @param f Исходный полином, который нужно разложить.
 * @param z Случайный параметр, используемый для генерации A(x) = x + z.
 * @return Полином H(x).
 */
Polynomial compute_H(const Polynomial& f, uint64_t z);

/**
 * @brief Рекурсивная функция факторизации полинома на неприводимые множители.
 *
 * Алгоритм пытается найти нетривиальный делитель полинома, используя случайные сдвиги
 * и вычисление НОД. Если делитель найден, функция рекурсивно вызывается для делителя
 * и частного.
 *
 * @param poly             Полином для факторизации.
 * @param factors          Вектор для сохранения найденных множителей.
 * @param live_root_count  Указатель на счетчик найденных линейных множителей (корней).
 * @param depth            Текущая глубина рекурсии (для форматирования логов).
 * @param max_attempts     Максимальное количество попыток подобрать случайное z для текущего уровня.
 * @param verbose_log_stream Поток для подробного логирования шагов (nullptr, если логирование отключено).
 * @param attempts_counter Указатель на общий счетчик попыток (инкрементируется при каждой попытке).
 */
void factorize_recursive(
    Polynomial poly,
    std::vector<Polynomial>& factors,
    int* live_root_count = nullptr,
    int depth = 0,
    int max_attempts = 50,
    std::ostream* verbose_log_stream = nullptr,
    int* attempts_counter = nullptr
);
