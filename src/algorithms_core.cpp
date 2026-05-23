#include "algorithms_core.h"
#include <iostream>
#include <random>

extern std::mt19937_64 gen;

/**
 * @brief Вычисляет полином H(x) = (x + z)^((p-1)/2) mod f(x).
 *
 * Этот шаг основан на малой теореме Ферма и свойствах квадратичных вычетов.
 * Для простого p > 2, (x+z)^((p-1)/2) mod p принимает значения 1 или -1 (p-1)
 * для корней уравнения, что позволяет разделить полином на множители через НОД.
 *
 * @param f Полином, по которому берется модуль.
 * @param z Случайное число для сдвига.
 * @return Полином H(x).
 */
Polynomial compute_H(const Polynomial& f, uint64_t z) {
    uint64_t p = f.mod_p;
    std::vector<uint64_t> a_coeffs = {z % p, 1};
    Polynomial A(a_coeffs, p);
    
    if (p == 2) {
        return A.mod(f);
    }
    
    uint64_t exponent = (p - 1) / 2;
    return f.poly_pow_mod(A, exponent, f);
}

/**
 * @brief Основная рекурсивная процедура факторизации.
 *
 * Алгоритм работает следующим образом:
 * 1. Если степень полинома <= 1, он является неприводимым (или линейным корнем).
 * 2. Иначе, пытаемся найти нетривиальный делитель G(x) полинома f(x).
 *    - Генерируем случайное z.
 *    - Вычисляем H(x) = (x+z)^((p-1)/2) mod f(x).
 *    - Вычисляем GCD(H(x) - 1, f(x)) и GCD(H(x) + 1, f(x)).
 *    - Если НОД имеет степень больше 0 и меньше степени f, то мы нашли делитель.
 * 3. Если делитель найден, рекурсивно факторизуем делитель и частное.
 * 4. Если после max_attempts делитель не найден, полином считается неприводимым.
 *
 * @param poly             Полином для разложения.
 * @param factors          Список найденных множителей.
 * @param live_root_count  Счетчик линейных множителей.
 * @param depth            Глубина рекурсии.
 * @param max_attempts     Лимит попыток на данном уровне рекурсии.
 * @param verbose_log_stream Поток для логов.
 * @param attempts_counter Счетчик общих попыток.
 */
void factorize_recursive(
    Polynomial poly,
    std::vector<Polynomial>& factors,
    int* live_root_count,
    int depth,
    int max_attempts,
    std::ostream* verbose_log_stream,
    int* attempts_counter
) {
    std::string indent(depth * 2, ' ');
    
    if (verbose_log_stream) {
        *verbose_log_stream << indent << ">> Факторизация полинома степени " << poly.degree()
                            << ": " << poly << std::endl;
    }

    // Базовый случай рекурсии: линейный множитель или константа
    if (poly.degree() <= 1) {
        if (poly.degree() == 1) {
            factors.push_back(poly);
            if (live_root_count) {
                (*live_root_count)++;
                // Обновление статуса в реальном времени в консоли
                std::cout << "\rНайдено линейных корней: " << *live_root_count << "   " << std::flush;
            }
            if (verbose_log_stream) {
                *verbose_log_stream << indent << "<< Найден линейный множитель: " << poly << std::endl;
            }
        }
        return;
    }

    bool found_factor = false;
    Polynomial G1;

    // Цикл попыток найти нетривиальный делитель
    for (int attempt = 1; attempt <= max_attempts; ++attempt) {
        if (attempts_counter) {
            (*attempts_counter)++;
        }

        // Генерация случайного z из диапазона [0, p-1]
        std::uniform_int_distribution<uint64_t> dis(0, poly.mod_p - 1);
        uint64_t z = dis(gen);

        if (verbose_log_stream) {
            *verbose_log_stream << indent << "  Попытка #" << attempt << ": z = " << z << std::endl;
        }

        // Шаг 1: Вычисление H(x)
        Polynomial H = compute_H(poly, z);
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "    H(x) = " << H << std::endl;
        }

        // Шаг 2: Попытка выделить делитель через GCD(H - 1, f)
        Polynomial G = Polynomial::gcd(H.sub_constant(1), poly);
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "    GCD(H - 1, f) = " << G 
                                << " (степень " << G.degree() << ")" << std::endl;
        }

        // Проверка на нетривиальность делителя
        if (G.degree() > 0 && G.degree() < poly.degree()) {
            found_factor = true;
            G1 = G;
            if (verbose_log_stream) {
                *verbose_log_stream << indent << "    [УСПЕХ] Найден делитель через H-1." << std::endl;
            }
            break;
        }

        // Шаг 3: Попытка выделить делитель через GCD(H + 1, f)
        G = Polynomial::gcd(H.add_constant(1), poly);
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "    GCD(H + 1, f) = " << G 
                                << " (степень " << G.degree() << ")" << std::endl;
        }

        if (G.degree() > 0 && G.degree() < poly.degree()) {
            found_factor = true;
            G1 = G;
            if (verbose_log_stream) {
                *verbose_log_stream << indent << "    [УСПЕХ] Найден делитель через H+1." << std::endl;
            }
            break;
        }

        if (verbose_log_stream) {
            *verbose_log_stream << indent << "    [НЕУДАЧА] Делитель тривиален." << std::endl;
        }
    }

    if (found_factor) {
        // Рекурсивный вызов для найденного делителя
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "-> Рекурсия для G1 (степень " << G1.degree() << ")" << std::endl;
        }
        factorize_recursive(G1, factors, live_root_count, depth + 1, max_attempts, verbose_log_stream, attempts_counter);

        // Вычисление частного
        Polynomial Q = poly.divide(G1);
        
        // Рекурсивный вызов для частного
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "-> Рекурсия для Q (степень " << Q.degree() << ")" << std::endl;
        }
        factorize_recursive(Q, factors, live_root_count, depth + 1, max_attempts, verbose_log_stream, attempts_counter);
    } else {
        // Если делитель не найден за максимальное число попыток, считаем полином неприводимым
        factors.push_back(poly);
        if (verbose_log_stream) {
            *verbose_log_stream << indent << "<< Неприводимый множитель (лимит попыток исчерпан): " 
                                << poly << std::endl;
        }
    }
}
