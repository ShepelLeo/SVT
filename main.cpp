#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <chrono>
#include <iomanip>

// INMOST headers
#include "inmost.h"

using namespace INMOST;
using namespace std;

// Точное решение u = cos(5x)sin(y)
double exact_solution(double x, double y) {
    return cos(5.0 * x) * sin(y);
}

// Правая часть уравнения f = -Delta u
// Для u = cos(5x)sin(y):
// d^2u/dx^2 = -25cos(5x)sin(y)
// d^2u/dy^2 = -cos(5x)sin(y)
// f = -Delta u = 25cos(5x)sin(y) + cos(5x)sin(y) = 26cos(5x)sin(y)
double right_hand_side(double x, double y) {
    return 26.0 * cos(5.0 * x) * sin(y);
}

// Граничные условия (значения точного решения на границе)
double boundary_condition(double x, double y) {
    return exact_solution(x, y);
}

int main(int argc, char* argv[]) {
    // Инициализация INMOST
    Solver::Initialize(&argc, &argv);


    // Параметры задачи
    vector<int> grid_sizes = {8, 16, 32, 64, 128};
    vector<double> c_errors, l2_errors, grid_steps;
    vector<double> assembly_times, solution_times;

    for (int N : grid_sizes) {
        cout << "Расчет для сетки " << N << "x" << N << endl;
        double h = 1.0 / N; // Шаг сетки
        grid_steps.push_back(h);

        // Засекаем время сборки
        auto assembly_start = chrono::high_resolution_clock::now();

        // Общее количество узлов сетки (включая граничные)
        int total_nodes = (N + 1) * (N + 1);

        // Количество внутренних узлов (неизвестных)
        int interior_nodes = (N - 1) * (N - 1);

        // Инициализация матрицы и правой части через конструкторы
        Sparse::Matrix A("A", 0, interior_nodes);
        Sparse::Vector b("b", 0, interior_nodes);
        Sparse::Vector u_exact("u_exact", 0, interior_nodes);
        // Отображение из 2D-индексов в 1D-индекс для внутренних узлов
        auto index = [N](int i, int j) -> int {
            return (i - 1) * (N - 1) + (j - 1);
        };

        // Заполнение матрицы и правой части
        for (int i = 1; i < N; i++) {
            for (int j = 1; j < N; j++) {
                double x = i * h;
                double y = j * h;

                int row = index(i, j);

                // Заполнение строки матрицы для пятиточечного шаблона
                A[row][row] = 4.0 / (h * h);  // Центральный узел

                // Соседние узлы
                if (i > 1) A[row][index(i-1, j)] = -1.0 / (h * h);  // Левый сосед
                if (i < N-1) A[row][index(i+1, j)] = -1.0 / (h * h);  // Правый сосед
                if (j > 1) A[row][index(i, j-1)] = -1.0 / (h * h);  // Нижний сосед
                if (j < N-1) A[row][index(i, j+1)] = -1.0 / (h * h);  // Верхний сосед

                // Правая часть
                b[row] = right_hand_side(x, y);

                // Учет граничных условий в правой части
                if (i == 1) b[row] += boundary_condition((i-1)*h, y) / (h * h);  // Левая граница
                if (i == N-1) b[row] += boundary_condition((i+1)*h, y) / (h * h);  // Правая граница
                if (j == 1) b[row] += boundary_condition(x, (j-1)*h) / (h * h);  // Нижняя граница
                if (j == N-1) b[row] += boundary_condition(x, (j+1)*h) / (h * h);  // Верхняя граница

                // Сохраняем точное решение для сравнения
                u_exact[row] = exact_solution(x, y);
            }
        }
        // Завершение времени сборки
        auto assembly_end = chrono::high_resolution_clock::now();
        chrono::duration<double> assembly_duration = assembly_end - assembly_start;
        assembly_times.push_back(assembly_duration.count());

        // Решение системы с помощью INMOST
        auto solution_start = chrono::high_resolution_clock::now();
        // Создание решателя
        Solver solver("inner_mlmptiluc");
        solver.SetParameter("absolute_tolerance", "1e-10");
        solver.SetParameter("relative_tolerance", "1e-8");
        solver.SetParameter("maximum_iterations", "1000");

        // Инициализация решателя
        solver.SetMatrix(A);
        // Решение системы
        Sparse::Vector sol("sol", 0, interior_nodes);
        solver.Solve(b, sol);

        auto solution_end = chrono::high_resolution_clock::now();
        chrono::duration<double> solution_duration = solution_end - solution_start;
        solution_times.push_back(solution_duration.count());

        // Вычисление ошибки
        double max_error = 0.0;  // C-норма (максимум модуля разности)
        double l2_error = 0.0;   // L2-норма

        for (int i = 0; i < interior_nodes; i++) {
            double error = fabs(sol[i] - u_exact[i]);
            max_error = max(max_error, error);
            l2_error += error * error;
        }

        l2_error = sqrt(l2_error / interior_nodes);

        c_errors.push_back(max_error);
        l2_errors.push_back(l2_error);

        cout << "Ошибка в C-норме: " << max_error << endl;
        cout << "Ошибка в L2-норме: " << l2_error << endl;
        cout << "Время сборки: " << assembly_duration.count() << " сек." << endl;
        cout << "Время решения: " << solution_duration.count() << " сек." << endl;
        cout << "Количество итераций: " << solver.Iterations() << endl;
        cout << "------------------------------------" << endl;
    }

    // Сохранение результатов в файлы для построения графиков
    ofstream error_file("errors.txt");
    ofstream time_file("times.txt");

    error_file << "# h C_error L2_error\n";
    for (size_t i = 0; i < grid_steps.size(); i++) {
        error_file << grid_steps[i] << " " << c_errors[i] << " " << l2_errors[i] << "\n";
    }

    time_file << "# N Assembly_time Solution_time\n";
    for (size_t i = 0; i < grid_sizes.size(); i++) {
        time_file << grid_sizes[i]*grid_sizes[i] << " " << assembly_times[i] << " " << solution_times[i] << "\n";
    }

    Solver::Finalize();
    return 0;
}