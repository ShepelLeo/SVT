import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib as mpl

# Настройка стиля для графиков
plt.style.use('seaborn-v0_8-whitegrid')
mpl.rcParams['figure.figsize'] = (10, 6)
mpl.rcParams['font.size'] = 12

# Загрузка данных
def load_solution(filename):
    return pd.read_csv(filename)

# Построение графика решения
def plot_solution():
    solution = load_solution('solution_detailed.csv')

    plt.figure(figsize=(12, 8))
    plt.plot(solution['x'], solution['exact'], 'b-', linewidth=2, label='Точное решение')
    plt.plot(solution['x'], solution['numerical'], 'ro--', markersize=4, label='Численное решение')

    plt.xlabel('x')
    plt.ylabel('u(x)')
    plt.title('Решение уравнения Лапласа: u = 1/(x² + 10)')
    plt.legend()
    plt.grid(True)
    plt.savefig('solution_plot.png', dpi=300, bbox_inches='tight')
    plt.close()

    # График ошибки
    plt.figure(figsize=(12, 6))
    plt.plot(solution['x'], solution['error'], 'g-', linewidth=2)
    plt.xlabel('x')
    plt.ylabel('Ошибка |u_num - u_exact|')
    plt.title('Ошибка численного решения')
    plt.grid(True)
    plt.savefig('error_plot.png', dpi=300, bbox_inches='tight')
    plt.close()

# Построение графиков сходимости
def plot_convergence():
    conv_data = pd.read_csv('convergence.csv')

    # Добавим уклон для сравнения порядка сходимости (h^2)
    h_values = conv_data['h'].values
    ref_values = h_values**2 * conv_data['c_norm'].iloc[0] / h_values[0]**2

    # График сходимости для C-нормы
    plt.figure(figsize=(10, 8))
    plt.loglog(h_values, conv_data['c_norm'], 'bo-', linewidth=2, markersize=8, label='C-норма')
    plt.loglog(h_values, ref_values, 'k--', linewidth=1.5, label='h²')

    plt.xlabel('Шаг сетки (h)')
    plt.ylabel('Ошибка (C-норма)')
    plt.title('Сходимость в C-норме')
    plt.legend()
    plt.grid(True)
    plt.savefig('c_norm_convergence.png', dpi=300, bbox_inches='tight')
    plt.close()

    # График сходимости для L2-нормы
    ref_values_l2 = h_values**2 * conv_data['l2_norm'].iloc[0] / h_values[0]**2

    plt.figure(figsize=(10, 8))
    plt.loglog(h_values, conv_data['l2_norm'], 'ro-', linewidth=2, markersize=8, label='L2-норма')
    plt.loglog(h_values, ref_values_l2, 'k--', linewidth=1.5, label='h²')

    plt.xlabel('Шаг сетки (h)')
    plt.ylabel('Ошибка (L2-норма)')
    plt.title('Сходимость в L2-норме')
    plt.legend()
    plt.grid(True)
    plt.savefig('l2_norm_convergence.png', dpi=300, bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    plot_solution()
    plot_convergence()
    print("Графики сохранены в текущую директорию.")