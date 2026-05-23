#include <iostream>
#include <fstream>
#include <random>
#include <string>
#include <locale>
#include <vector>
#include <algorithm>
#include <sstream>
#include <iomanip>
#include <chrono>
#include "poly.h"
#include "algorithms_core.h"
#include "utils.h"

// Глобальные переменные
std::ofstream g_log_file;
std::random_device rd;
std::mt19937_64 gen(rd());

void log_to_file(const std::string& msg) {
    if (g_log_file.is_open()) {
        g_log_file << msg << std::endl;
    }
}

int count_nonzero_coeffs(const Polynomial& p) {
    int count = 0;
    for (auto c : p.coeffs) {
        if (c != 0) count++;
    }
    return count;
}

enum class OutputMode {
    TERMINAL,
    FILE_OUTPUT
};

/**
 * @brief Основная функция выполнения разложения полинома.
 */
void run_factorization(
    const Polynomial& f,
    OutputMode mode,
    const std::string& output_filename,
    bool show_time,
    bool show_iterations,
    int max_attempts,
    bool verbose_steps
) {
    std::cout << "Запуск факторизации..." << std::endl;
    
    if (g_log_file.is_open()) {
        g_log_file << "Начало факторизации полинома степени " << f.degree() << std::endl;
    }

    int live_count = 0;
    std::vector<Polynomial> factors;
    
    std::ofstream verbose_log;
    std::ostream* verbose_stream_ptr = nullptr;
    
    int effective_attempts = max_attempts;
    if (verbose_steps && f.degree() <= 20) {
        effective_attempts = 10;
        std::cout << "Для флага -v установлено максимальное количество попыток: 10" << std::endl;
    }

    bool enable_verbose_log = verbose_steps && (f.degree() <= 20);
    if (enable_verbose_log) {
        verbose_log.open("berlekamp_verbose_steps.txt", std::ios::trunc);
        if (verbose_log.is_open()) {
            verbose_log << "ПОДРОБНЫЙ ЛОГ ШАГОВ АЛГОРИТМА" << std::endl;
            verbose_log << "Полином: " << f << std::endl;
            verbose_log << "Макс. попыток: " << effective_attempts << std::endl;
            verbose_log << "----------------------------------------" << std::endl;
            verbose_stream_ptr = &verbose_log;
            std::cout << "Подробные шаги работы алгоритма прописаны в berlekamp_verbose_steps.txt" << std::endl;
        }
    }

    int total_attempts = 0;
    auto start_algo = std::chrono::high_resolution_clock::now();
    
    factorize_recursive(f, factors, &live_count, 0, effective_attempts, verbose_stream_ptr, &total_attempts);
    
    auto end_algo = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(end_algo - start_algo).count();

    if (verbose_stream_ptr && verbose_log.is_open()) {
        verbose_log.close();
    }

    std::cout << "\rНайдено линейных корней: " << live_count << " (Готово)   " << std::endl;

    // --- Формирование отчета ---
    std::ofstream report_file;
    bool use_report_file = (mode == OutputMode::FILE_OUTPUT && !output_filename.empty());
    
    if (use_report_file) {
        report_file.open(output_filename, std::ios::trunc);
        if (!report_file.is_open()) {
            std::cerr << "Ошибка: не удалось открыть файл для вывода: " << output_filename << std::endl;
            use_report_file = false;
        }
    }

    auto write_console = [&](const std::string& msg) {
        std::cout << msg << std::endl;
    };

    // Вывод времени и итераций в консоль (если запрошено) и в лог
    if (show_time) {
        std::stringstream time_ss;
        time_ss << "Время работы алгоритма: " << std::fixed << std::setprecision(6) << elapsed << " сек.";
        write_console(time_ss.str());
        if (g_log_file.is_open()) g_log_file << time_ss.str() << std::endl;
    }

    if (show_iterations) {
        std::stringstream iter_ss;
        iter_ss << "Попыток разложения неприводимой части: " << total_attempts;
        write_console(iter_ss.str());
        if (g_log_file.is_open()) g_log_file << iter_ss.str() << std::endl;
    }

    // Разделение множителей
    std::vector<Polynomial> linear_factors;
    std::vector<Polynomial> irreducible_factors;
    
    for (const auto& fac : factors) {
        if (fac.degree() == 1) {
            linear_factors.push_back(fac);
        } else {
            irreducible_factors.push_back(fac);
        }
    }

    std::sort(linear_factors.begin(), linear_factors.end(), [](const Polynomial& a, const Polynomial& b) {
        return a.coeffs[0] < b.coeffs[0];
    });

    // Формирование строки полного разложения для файла отчета
    std::string full_factorization_str;
    for (const auto& fac : factors) {
        if (fac.degree() == 1) {
            uint64_t root = (fac.mod_p - fac.coeffs[0]) % fac.mod_p;
            full_factorization_str += "(x-" + std::to_string(root) + ")";
        } else {
            full_factorization_str += "(" + fac.to_string() + ")";
        }
    }

    // Запись полного разложения в файл отчета (всегда, если файл открыт)
    if (use_report_file) {
        report_file << "--- Полное разложение ---" << std::endl;
        report_file << full_factorization_str << std::endl;
        report_file << "-------------------------" << std::endl;
    }

    // Вывод в консоль (краткий или подробный в зависимости от размера)
    bool compact_possible = (linear_factors.size() <= 20);
    if (compact_possible) {
        for (const auto& irred : irreducible_factors) {
            if (count_nonzero_coeffs(irred) > 20) {
                compact_possible = false;
                break;
            }
        }
    }

    if (compact_possible) {
        write_console("Разложение: " + full_factorization_str);
    } else {
        write_console("Количество найденных множителей: " + std::to_string(factors.size()));
        
        // В консоль только первые 20 линейных
        int count_to_print = std::min(static_cast<int>(linear_factors.size()), 20);
        if (count_to_print > 0) {
            std::cout << "Линейные множители (первые " << count_to_print << "):" << std::endl;
            for (int i = 0; i < count_to_print; ++i) {
                uint64_t root = (linear_factors[i].mod_p - linear_factors[i].coeffs[0]) % linear_factors[i].mod_p;
                std::cout << "  (x-" << root << ")" << std::endl;
            }
            if (linear_factors.size() > 20) {
                std::cout << "  ... и еще " << (linear_factors.size() - 20) << " линейных множителей." << std::endl;
            }
        }

        if (!irreducible_factors.empty()) {
            // Исправленный вывод заголовка для неприводимых множителей
            if (irreducible_factors.size() == 1) {
                std::cout << "Неприводимый множитель:" << std::endl;
            } else {
                std::cout << "Неприводимые множители:" << std::endl;
            }
            
            for (size_t i = 0; i < irreducible_factors.size(); ++i) {
                const auto& fac = irreducible_factors[i];
                std::stringstream ss;
                // Если множитель один, номер не нужен, иначе добавляем номер
                if (irreducible_factors.size() > 1) {
                    ss << "  Множитель #" << (i + 1) << " (степень " << fac.degree() << "): ";
                } else {
                    ss << "  (степень " << fac.degree() << "): ";
                }
                
                int nonzero_count = 0;
                for (int j = fac.degree(); j >= 0; --j) {
                    if (fac.coeffs[j] != 0) {
                        if (nonzero_count < 20) {
                            if (nonzero_count > 0) ss << " + ";
                            if (j == 0) ss << fac.coeffs[j];
                            else if (j == 1) ss << fac.coeffs[j] << "*x";
                            else ss << fac.coeffs[j] << "*x^" << j;
                        }
                        nonzero_count++;
                    }
                }
                if (nonzero_count > 20) ss << " ...";
                std::cout << ss.str() << std::endl;
            }
        }

        if (!use_report_file) {
            std::cout << "Полное разложение записано в berlekamp_log.txt" << std::endl;
            if (g_log_file.is_open()) {
                g_log_file << "--- Полное разложение ---" << std::endl;
                g_log_file << full_factorization_str << std::endl;
            }
        }
    }

    if (use_report_file) {
        report_file.close();
        std::cout << "Полный отчет сохранен в: " << output_filename << std::endl;
    }
}

void print_help() {
    std::cout << "Использование:" << std::endl;
    std::cout << "  ./berlekamp [опции]" << std::endl;
    std::cout << std::endl;
    std::cout << "Описание:" << std::endl;
    std::cout << "  Алгоритм Берлекэмпа — Рабина для факторизации многочленов над конечным полем Zp." << std::endl;
    std::cout << "  Задача: разложить заданный многочлен f(x) на произведение неприводимых множителей." << std::endl;
    std::cout << std::endl;
    std::cout << "Опции:" << std::endl;
    std::cout << "  -h, --help     : Показать эту справку" << std::endl;
    std::cout << "  -v, --verbose  : Подробный лог шагов алгоритма (сохраняется в berlekamp_verbose_steps.txt)" << std::endl;
    std::cout << "                   Работает только для полиномов степени <= 20." << std::endl;
    std::cout << "  -o <file>      : Сохранить полный отчет о разложении в указанный файл" << std::endl;
    std::cout << "  -i <file>      : Читать входные данные (p и полином) из файла" << std::endl;
    std::cout << "  -t             : Вывод времени работы алгоритма" << std::endl;
    std::cout << "  -n             : Вывод количества выполненных попыток подбора z" << std::endl;
    std::cout << "  -a <N>         : Максимальное количество попыток подбора z на одном уровне рекурсии" << std::endl;
    std::cout << "                   По умолчанию: 50." << std::endl;
    std::cout << std::endl;
    std::cout << "Формат входных данных в файле (-i):" << std::endl;
    std::cout << "  Строка 1: простое число p (характеристика поля)" << std::endl;
    std::cout << "  Строка 2: полином в формате 'x^2 + 3*x + 1' или подобном" << std::endl;
    std::cout << "            (поддерживаются знаки +, -, пробелы игнорируются)" << std::endl;
}

int main(int argc, char* argv[]) {
    setlocale(LC_ALL, "ru_RU.UTF-8");
    std::locale::global(std::locale("ru_RU.UTF-8"));

    bool verbose = false;
    bool show_time = false;
    bool show_iterations = false;
    std::string input_file = "";
    std::string output_file = "";
    OutputMode output_mode = OutputMode::TERMINAL;
    int max_attempts = 50;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            print_help();
            return 0;
        }
        else if (arg == "-v" || arg == "--verbose") {
            verbose = true;
        }
        else if (arg == "-t" || arg == "--time") {
            show_time = true;
        }
        else if (arg == "-n" || arg == "--iterations") {
            show_iterations = true;
        }
        else if (arg == "-o" || arg == "--output") {
            if (i + 1 < argc) {
                output_file = argv[++i];
                output_mode = OutputMode::FILE_OUTPUT;
            } else {
                std::cerr << "Ошибка: флаг -o требует указания имени файла." << std::endl;
                return 1;
            }
        }
        else if (arg == "-i" || arg == "--input") {
            if (i + 1 < argc) {
                input_file = argv[++i];
            } else {
                std::cerr << "Ошибка: флаг -i требует указания имени файла." << std::endl;
                return 1;
            }
        }
        else if (arg == "-a" || arg == "--attempts") {
            if (i + 1 < argc) {
                try {
                    max_attempts = std::stoi(argv[++i]);
                    if (max_attempts <= 0) max_attempts = 50;
                } catch (...) {
                    std::cerr << "Ошибка: неверное значение количества попыток." << std::endl;
                    return 1;
                }
            }
        }
    }

    g_log_file.open("berlekamp_log.txt", std::ios::trunc);
    if (!g_log_file.is_open()) {
        std::cerr << "Предупреждение: не удалось открыть файл логов berlekamp_log.txt" << std::endl;
    }

    uint64_t p = 0;
    std::string poly_str;

    if (!input_file.empty()) {
        std::ifstream infile(input_file);
        if (!infile.is_open()) {
            std::cerr << "Ошибка: не удалось открыть входной файл: " << input_file << std::endl;
            if (g_log_file.is_open()) g_log_file.close();
            return 1;
        }

        std::string line_p;
        if (std::getline(infile, line_p)) {
            try {
                p = std::stoull(line_p);
            } catch (...) {
                std::cerr << "Ошибка: неверный формат простого числа в файле." << std::endl;
                if (g_log_file.is_open()) g_log_file.close();
                return 1;
            }
        } else {
            std::cerr << "Ошибка: пустой входной файл." << std::endl;
            if (g_log_file.is_open()) g_log_file.close();
            return 1;
        }

        if (std::getline(infile, poly_str)) {
            while (!poly_str.empty() && (poly_str.back() == '\r' || poly_str.back() == '\n' || poly_str.back() == '%')) {
                poly_str.pop_back();
            }
        } else {
            std::cerr << "Ошибка: во входном файле отсутствует строка с полиномом." << std::endl;
            if (g_log_file.is_open()) g_log_file.close();
            return 1;
        }
        infile.close();
    } else {
        std::cout << "=== РАЗЛОЖЕНИЕ ПОЛИНОМА НА МНОЖИТЕЛИ ===" << std::endl;
        while (true) {
            std::cout << "Введите простое число p: ";
            std::string input_p;
            std::cin >> input_p;
            try {
                p = std::stoull(input_p);
                if (!is_prime_simple(p)) {
                    std::cout << "Ошибка: число " << p << " не является простым. Попробуйте снова." << std::endl;
                } else {
                    break;
                }
            } catch (...) {
                std::cout << "Ошибка: введите корректное целое число." << std::endl;
            }
        }
        std::cout << "Введите полином: " << std::endl;
        std::cout << "> ";
        std::cin.ignore();
        std::getline(std::cin, poly_str);
    }

    Polynomial f;
    try {
        f = Polynomial::from_string(poly_str, p);
        if (f.degree() < 0) {
            throw std::invalid_argument("Полином не может быть пустым или нулевым.");
        }
    } catch (const std::exception& e) {
        std::cerr << "Ошибка ввода полинома: " << e.what() << std::endl;
        if (g_log_file.is_open()) g_log_file.close();
        return 1;
    }

    std::cout << "Принят полином: " << f.to_truncated_string(20) << std::endl;
    
    if (g_log_file.is_open()) {
        g_log_file << "Интерактивный режим." << std::endl;
    }

    run_factorization(f, output_mode, output_file, show_time, show_iterations, max_attempts, verbose);

    if (g_log_file.is_open()) g_log_file.close();
    return 0;
}
