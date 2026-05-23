#include "poly.h"
#include <stdexcept>
#include <cctype>

/**
 * @brief Конструктор по умолчанию.
 * Инициализирует полином нулем в поле Zp (по умолчанию p=2).
 * @param p Модуль поля.
 */
Polynomial::Polynomial(uint64_t p) : mod_p(p) {
    coeffs.push_back(0);
}

/**
 * @brief Конструктор с инициализацией коэффициентами.
 * Сразу выполняет нормализацию (приведение коэффициентов по модулю p и удаление старших нулей).
 * @param c Вектор коэффициентов (индекс i соответствует степени x^i).
 * @param p Модуль поля.
 */
Polynomial::Polynomial(const std::vector<uint64_t>& c, uint64_t p) : coeffs(c), mod_p(p) {
    normalize();
}

/**
 * @brief Статический метод парсинга полинома из строки.
 * Поддерживает форматы вида "x^2 + 3*x + 1", "-x^3 + 5" и т.д.
 * Пробелы игнорируются. Коэффициенты приводятся по модулю p.
 * 
 * @param str Строковое представление полинома.
 * @param p Модуль поля.
 * @return Объект Polynomial.
 * @throws std::invalid_argument Если строка содержит некорректный синтаксис.
 */
Polynomial Polynomial::from_string(const std::string& str, uint64_t p) {
    Polynomial poly(p);
    if (str.empty()) return poly;

    // Удаление пробельных символов для упрощения парсинга
    std::string s;
    for (char c : str) {
        if (!std::isspace(static_cast<unsigned char>(c))) {
            s += c;
        }
    }

    if (s.empty()) return poly;

    // Добавление явного знака '+' в начало, если его нет, для унификации обработки
    if (s[0] != '-' && s[0] != '+') {
        s = "+" + s;
    }

    std::map<int, int64_t> terms; // Карта: степень -> коэффициент (может быть отрицательным до модификации)
    size_t i = 0;
    
    while (i < s.size()) {
        int sign = 1;
        if (s[i] == '+') {
            sign = 1;
            i++;
        } else if (s[i] == '-') {
            sign = -1;
            i++;
        } else {
            break; // Некорректный формат, прерывание
        }

        uint64_t coeff = 0;
        bool coeff_defined = false;
        
        // Парсинг числового коэффициента
        size_t start_num = i;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
            i++;
        }

        if (i > start_num) {
            std::string num_str = s.substr(start_num, i - start_num);
            coeff = std::stoull(num_str);
            coeff_defined = true;
        }

        // Пропуск символа умножения '*', если он есть
        if (i < s.size() && s[i] == '*') {
            i++;
        }

        int power = 0;
        // Парсинг переменной 'x' и степени
        if (i < s.size() && s[i] == 'x') {
            i++;
            if (!coeff_defined) {
                coeff = 1; // Если перед x нет числа, коэффициент равен 1
            }
            
            // Проверка наличия степени '^'
            if (i < s.size() && s[i] == '^') {
                i++;
                size_t start_pow = i;
                while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
                    i++;
                }
                if (i > start_pow) {
                    std::string pow_str = s.substr(start_pow, i - start_pow);
                    power = std::stoi(pow_str);
                } else {
                    throw std::invalid_argument("Ошибка парсинга: ожидается степень после символа '^'");
                }
            } else {
                power = 1; // Если есть x, но нет ^, степень равна 1
            }
        } else {
            power = 0; // Если нет x, это свободный член
            if (!coeff_defined) {
                // Если был только знак, но нет числа и переменной, пропускаем
                continue;
            }
        }

        int64_t final_coeff = static_cast<int64_t>(coeff) * sign;
        terms[power] += final_coeff;
    }

    if (terms.empty()) {
        poly.coeffs.push_back(0);
        return poly;
    }

    // Определение максимальной степени для выделения памяти
    int max_deg = terms.rbegin()->first;
    poly.coeffs.resize(max_deg + 1, 0);

    // Заполнение вектора коэффициентов с учетом модуля
    for (const auto& pair : terms) {
        int deg = pair.first;
        int64_t c = pair.second;
        
        // Приведение по модулю p с обработкой отрицательных значений
        int64_t val_mod = c % static_cast<int64_t>(p);
        if (val_mod < 0) {
            val_mod += p;
        }
        
        if (deg >= 0 && deg <= max_deg) {
            poly.coeffs[deg] = static_cast<uint64_t>(val_mod);
        }
    }

    poly.normalize();
    return poly;
}

/**
 * @brief Вычисление наибольшего общего делителя (НОД) двух полиномов.
 * Использует алгоритм Евклида. Результат нормируется так, чтобы старший коэффициент был равен 1.
 * 
 * @param a Первый полином.
 * @param b Второй полином.
 * @return НОД(a, b).
 */
Polynomial Polynomial::gcd(Polynomial a, Polynomial b) {
    while (!b.is_zero()) {
        Polynomial r = a.mod(b);
        a = b;
        b = r;
    }
    
    // Нормировка: делаем полином примитивным (старший коэффициент = 1)
    if (a.degree() >= 0) {
        uint64_t lead = a.coeffs[a.degree()];
        if (lead != 1 && lead != 0) {
            // Используем малую теорему Ферма для нахождения обратного элемента: a^(p-2) mod p
            uint64_t inv_lead = pow_mod(lead, a.mod_p - 2, a.mod_p);
            a = a.mul_scalar(inv_lead);
        }
    }
    return a;
}

/**
 * @brief Нормализация полинома.
 * 1. Приводит все коэффициенты по модулю p.
 * 2. Удаляет старшие нулевые коэффициенты.
 * 3. Гарантирует, что нулевой полином представлен как [0].
 */
void Polynomial::normalize() {
    for (auto& c : coeffs) {
        c %= mod_p;
    }
    while (!coeffs.empty() && coeffs.back() == 0) {
        coeffs.pop_back();
    }
    if (coeffs.empty()) {
        coeffs.push_back(0);
    }
}

/**
 * @brief Получение степени полинома.
 * @return Степень полинома. Возвращает -1, если полином пуст (не должно происходить при корректной нормализации).
 */
int Polynomial::degree() const {
    if (coeffs.empty()) return -1;
    return static_cast<int>(coeffs.size()) - 1;
}

/**
 * @brief Проверка полинома на равенство нулю.
 * @return true, если степень 0 и единственный коэффициент равен 0.
 */
bool Polynomial::is_zero() const {
    return degree() == 0 && coeffs[0] == 0;
}

/**
 * @brief Сложение двух полиномов.
 * @param other Слагаемое.
 * @return Результат сложения (this + other) mod p.
 */
Polynomial Polynomial::add(const Polynomial& other) const {
    size_t max_size = std::max(coeffs.size(), other.coeffs.size());
    std::vector<uint64_t> res(max_size, 0);
    
    for (size_t i = 0; i < coeffs.size(); ++i) {
        res[i] = (res[i] + coeffs[i]) % mod_p;
    }
    for (size_t i = 0; i < other.coeffs.size(); ++i) {
        res[i] = (res[i] + other.coeffs[i]) % mod_p;
    }
    
    return Polynomial(res, mod_p);
}

/**
 * @brief Вычитание двух полиномов.
 * @param other Вычитаемое.
 * @return Результат вычитания (this - other) mod p.
 */
Polynomial Polynomial::sub(const Polynomial& other) const {
    size_t max_size = std::max(coeffs.size(), other.coeffs.size());
    std::vector<uint64_t> res(max_size, 0);
    
    // Копируем коэффициенты первого полинома
    for (size_t i = 0; i < coeffs.size(); ++i) {
        res[i] = coeffs[i];
    }
    // Вычитаем коэффициенты второго полинома с учетом модуля
    for (size_t i = 0; i < other.coeffs.size(); ++i) {
        res[i] = (res[i] + mod_p - other.coeffs[i]) % mod_p;
    }
    
    return Polynomial(res, mod_p);
}

/**
 * @brief Умножение двух полиномов.
 * @param other Множитель.
 * @return Результат умножения (this * other) mod p.
 */
Polynomial Polynomial::mul(const Polynomial& other) const {
    if (is_zero() || other.is_zero()) {
        return Polynomial(std::vector<uint64_t>{0}, mod_p);
    }
    
    size_t new_deg = degree() + other.degree();
    std::vector<uint64_t> res(new_deg + 1, 0);
    
    for (size_t i = 0; i < coeffs.size(); ++i) {
        for (size_t j = 0; j < other.coeffs.size(); ++j) {
            uint64_t prod = mul_mod(coeffs[i], other.coeffs[j], mod_p);
            res[i + j] = (res[i + j] + prod) % mod_p;
        }
    }
    
    return Polynomial(res, mod_p);
}

/**
 * @brief Остаток от деления одного полинома на другой.
 * Реализует классический алгоритм деления уголком.
 * 
 * @param divisor Делитель.
 * @return Остаток (this % divisor).
 * @throws std::invalid_argument Если делитель является нулевым полиномом.
 */
Polynomial Polynomial::mod(const Polynomial& divisor) const {
    if (divisor.degree() < 0) {
        throw std::invalid_argument("Ошибка: деление на нулевой полином");
    }
    if (degree() < divisor.degree()) {
        return *this;
    }

    std::vector<uint64_t> remainder = coeffs;
    int deg_div = divisor.degree();
    uint64_t lead_div = divisor.coeffs[deg_div];
    
    // Находим обратный элемент к старшему коэффициенту делителя
    uint64_t inv_lead = pow_mod(lead_div, mod_p - 2, mod_p);
    
    int curr_deg = degree();
    while (curr_deg >= deg_div && !remainder.empty()) {
        if (remainder[curr_deg] == 0) {
            curr_deg--;
            continue;
        }
        
        // Коэффициент, на который нужно умножить делитель
        uint64_t coeff = mul_mod(remainder[curr_deg], inv_lead, mod_p);
        int shift = curr_deg - deg_div;
        
        // Вычитаем сдвинутый делитель из остатка
        for (int i = 0; i <= deg_div; ++i) {
            uint64_t val = mul_mod(divisor.coeffs[i], coeff, mod_p);
            if (shift + i < static_cast<int>(remainder.size())) {
                remainder[shift + i] = (remainder[shift + i] + mod_p - val) % mod_p;
            }
        }
        curr_deg--;
    }
    
    Polynomial res(remainder, mod_p);
    res.normalize();
    return res;
}

/**
 * @brief Целочисленное деление полиномов (получение частного).
 * 
 * @param divisor Делитель.
 * @return Частное (this / divisor).
 * @throws std::invalid_argument Если делитель является нулевым полиномом.
 */
Polynomial Polynomial::divide(const Polynomial& divisor) const {
    if (divisor.degree() < 0) {
        throw std::invalid_argument("Ошибка: деление на нулевой полином");
    }
    if (degree() < divisor.degree()) {
        return Polynomial(std::vector<uint64_t>{0}, mod_p);
    }

    std::vector<uint64_t> quotient(degree() - divisor.degree() + 1, 0);
    std::vector<uint64_t> remainder = coeffs;
    
    int deg_div = divisor.degree();
    uint64_t lead_div = divisor.coeffs[deg_div];
    uint64_t inv_lead = pow_mod(lead_div, mod_p - 2, mod_p);
    
    int curr_deg = degree();
    while (curr_deg >= deg_div) {
        if (remainder[curr_deg] == 0) {
            curr_deg--;
            continue;
        }
        
        uint64_t coeff = mul_mod(remainder[curr_deg], inv_lead, mod_p);
        int shift = curr_deg - deg_div;
        quotient[shift] = coeff;
        
        for (int i = 0; i <= deg_div; ++i) {
            uint64_t val = mul_mod(divisor.coeffs[i], coeff, mod_p);
            if (shift + i < static_cast<int>(remainder.size())) {
                remainder[shift + i] = (remainder[shift + i] + mod_p - val) % mod_p;
            }
        }
        curr_deg--;
    }
    
    Polynomial res(quotient, mod_p);
    res.normalize();
    return res;
}

/**
 * @brief Возведение полинома в степень по модулю другого полинома.
 * Использует метод быстрого возведения в степень (square-and-multiply).
 * 
 * @param base Базовый полином.
 * @param exp Показатель степени.
 * @param modulus_poly Модуль (полином, по которому берется остаток).
 * @return Результат (base ^ exp) % modulus_poly.
 */
Polynomial Polynomial::poly_pow_mod(Polynomial base, uint64_t exp, const Polynomial& modulus_poly) const {
    Polynomial result({1}, mod_p); // Единичный полином
    base = base.mod(modulus_poly);
    
    while (exp > 0) {
        if (exp & 1) {
            result = result.mul(base).mod(modulus_poly);
        }
        base = base.mul(base).mod(modulus_poly);
        exp >>= 1;
    }
    return result;
}

/**
 * @brief Добавление скаляра (константы) к полиному.
 * @param c Константа.
 * @return Новый полином (this + c).
 */
Polynomial Polynomial::add_constant(uint64_t c) const {
    Polynomial res = *this;
    if (res.coeffs.empty()) {
        res.coeffs.push_back(c % mod_p);
    } else {
        res.coeffs[0] = (res.coeffs[0] + c) % mod_p;
    }
    res.normalize();
    return res;
}

/**
 * @brief Вычитание скаляра (константы) из полинома.
 * @param c Константа.
 * @return Новый полином (this - c).
 */
Polynomial Polynomial::sub_constant(uint64_t c) const {
    Polynomial res = *this;
    if (res.coeffs.empty()) {
        res.coeffs.push_back((mod_p - (c % mod_p)) % mod_p);
    } else {
        res.coeffs[0] = (res.coeffs[0] + mod_p - (c % mod_p)) % mod_p;
    }
    res.normalize();
    return res;
}

/**
 * @brief Умножение полинома на скаляр.
 * @param scalar Скаляр.
 * @return Новый полином (this * scalar).
 */
Polynomial Polynomial::mul_scalar(uint64_t scalar) const {
    std::vector<uint64_t> res(coeffs.size());
    scalar %= mod_p;
    for (size_t i = 0; i < coeffs.size(); ++i) {
        res[i] = mul_mod(coeffs[i], scalar, mod_p);
    }
    return Polynomial(res, mod_p);
}

/**
 * @brief Преобразование полинома в строку с усечением длинных выражений.
 * Используется для компактного вывода в консоль.
 * 
 * @param limit Максимальное количество ненулевых членов для отображения.
 * @return Строковое представление.
 */
std::string Polynomial::to_truncated_string(int limit) const {
    if (coeffs.empty()) return "0";
    
    std::ostringstream oss;
    bool first = true;
    int printed_count = 0;
    
    for (int i = degree(); i >= 0; --i) {
        if (coeffs[i] == 0) continue;
        
        if (printed_count >= limit) {
            oss << " ...";
            break;
        }
        
        if (!first) oss << " + ";
        first = false;
        
        if (i == 0) {
            oss << coeffs[i];
        } else if (i == 1) {
            if (coeffs[i] != 1) oss << coeffs[i] << "*x";
            else oss << "x";
        } else {
            if (coeffs[i] != 1) oss << coeffs[i] << "*x^" << i;
            else oss << "x^" << i;
        }
        printed_count++;
    }
    
    if (first) oss << "0";
    return oss.str();
}

/**
 * @brief Полное преобразование полинома в строку.
 * @return Строковое представление.
 */
std::string Polynomial::to_string() const {
    std::ostringstream oss;
    oss << *this;
    return oss.str();
}

/**
 * @brief Перегрузка оператора вывода в поток.
 * Форматирует полином в читаемом виде: "x^2 + 3*x + 1".
 * 
 * @param os Поток вывода.
 * @param p Полином.
 * @return Ссылка на поток.
 */
std::ostream& operator<<(std::ostream& os, const Polynomial& p) {
    if (p.coeffs.empty()) {
        os << "0";
        return os;
    }
    
    bool first = true;
    for (int i = p.degree(); i >= 0; --i) {
        if (p.coeffs[i] == 0) continue;
        
        if (!first) os << " + ";
        first = false;
        
        if (i == 0) {
            os << p.coeffs[i];
        } else if (i == 1) {
            if (p.coeffs[i] != 1) os << p.coeffs[i] << "*x";
            else os << "x";
        } else {
            if (p.coeffs[i] != 1) os << p.coeffs[i] << "*x^" << i;
            else os << "x^" << i;
        }
    }
    
    if (first) os << "0";
    return os;
}
