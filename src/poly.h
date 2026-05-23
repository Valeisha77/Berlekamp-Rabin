#pragma once

#include <vector>
#include <string>
#include <iostream>
#include <algorithm>
#include <map>
#include <sstream>
#include "utils.h"

/**
 * @class Polynomial
 * @brief Представляет многочлен над конечным полем Zp.
 *
 * Коэффициенты хранятся в векторе, где индекс соответствует степени x.
 * Например, coeffs[0] - свободный член, coeffs[1] - коэффициент при x^1.
 */
class Polynomial {
public:
    std::vector<uint64_t> coeffs; ///< Коэффициенты полинома.
    uint64_t mod_p;               ///< Характеристика поля (простое число p).

    /**
     * @brief Конструктор по умолчанию. Создает нулевой полином над полем Z2.
     * @param p Модуль поля (по умолчанию 2).
     */
    explicit Polynomial(uint64_t p = 2);

    /**
     * @brief Конструктор с заданными коэффициентами.
     * @param c Вектор коэффициентов.
     * @param p Модуль поля.
     */
    Polynomial(const std::vector<uint64_t>& c, uint64_t p);

    /**
     * @brief Парсинг полинома из строки.
     *
     * Ожидает формат вида "x^2 + 3*x + 1" или подобный.
     * Поддерживает знаки '+' и '-', пробелы игнорируются.
     *
     * @param str Строковое представление полинома.
     * @param p   Модуль поля.
     * @return Объект Polynomial.
     * @throws std::invalid_argument Если формат строки некорректен.
     */
    static Polynomial from_string(const std::string& str, uint64_t p);

    /**
     * @brief Нормализация полинома.
     *
     * Приводит все коэффициенты по модулю p и удаляет старшие нулевые коэффициенты.
     * Гарантирует, что нулевой полином имеет вид [0].
     */
    void normalize();

    /**
     * @brief Возвращает степень полинома.
     * @return Степень полинома. -1 для нулевого полинома.
     */
    int degree() const;

    /**
     * @brief Проверка на нулевой полином.
     * @return true, если полином равен 0.
     */
    bool is_zero() const;

    /**
     * @brief Сложение двух полиномов.
     * @param other Второй полином.
     * @return Результат сложения (this + other) mod p.
     */
    Polynomial add(const Polynomial& other) const;

    /**
     * @brief Вычитание двух полиномов.
     * @param other Вычитаемый полином.
     * @return Результат вычитания (this - other) mod p.
     */
    Polynomial sub(const Polynomial& other) const;

    /**
     * @brief Умножение двух полиномов.
     * @param other Множитель.
     * @return Результат умножения (this * other) mod p.
     */
    Polynomial mul(const Polynomial& other) const;

    /**
     * @brief Остаток от деления одного полинома на другой.
     * @param divisor Делитель.
     * @return Остаток (this % divisor).
     * @throws std::invalid_argument Если делитель нулевой.
     */
    Polynomial mod(const Polynomial& divisor) const;

    /**
     * @brief Целочисленное деление полиномов (частное).
     * @param divisor Делитель.
     * @return Частное (this / divisor).
     * @throws std::invalid_argument Если делитель нулевой.
     */
    Polynomial divide(const Polynomial& divisor) const;

    /**
     * @brief Возведение полинома в степень по модулю другого полинома.
     *
     * @param base         Базовый полином.
     * @param exp          Показатель степени.
     * @param modulus_poly Модуль (полином, по которому берется остаток).
     * @return Результат (base ^ exp) % modulus_poly.
     */
    Polynomial poly_pow_mod(Polynomial base, uint64_t exp, const Polynomial& modulus_poly) const;

    /**
     * @brief Добавление константы к полиному.
     * @param c Константа.
     * @return Новый полином (this + c).
     */
    Polynomial add_constant(uint64_t c) const;

    /**
     * @brief Вычитание константы из полинома.
     * @param c Константа.
     * @return Новый полином (this - c).
     */
    Polynomial sub_constant(uint64_t c) const;

    /**
     * @brief Вычисление наибольшего общего делителя (НОД) двух полиномов.
     * @param a Первый полином.
     * @param b Второй полином.
     * @return НОД(a, b), нормированный так, чтобы старший коэффициент был 1.
     */
    static Polynomial gcd(Polynomial a, Polynomial b);

    /**
     * @brief Умножение полинома на скаляр.
     * @param scalar Скаляр.
     * @return Новый полином (this * scalar).
     */
    Polynomial mul_scalar(uint64_t scalar) const;

    /**
     * @brief Вывод полинома в поток.
     *
     * Формат: x^2 + 3*x + 1.
     */
    friend std::ostream& operator<<(std::ostream& os, const Polynomial& p);

    /**
     * @brief Преобразование полинома в строку с усечением.
     * @param limit Максимальное количество ненулевых членов для вывода.
     * @return Строковое представление.
     */
    std::string to_truncated_string(int limit = 20) const;

    /**
     * @brief Полное преобразование полинома в строку.
     * @return Строковое представление.
     */
    std::string to_string() const;
};
