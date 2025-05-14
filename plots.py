import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

errors_data = np.loadtxt('errors.txt', skiprows=1)
times_data = np.loadtxt('times.txt', skiprows=1)

h = errors_data[:, 0]
c_error = errors_data[:, 1]
l2_error = errors_data[:, 2]

n = times_data[:, 0]
assembly_time = times_data[:, 1]
solution_time = times_data[:, 2]

plt.figure(figsize=(10, 6))
plt.loglog(h, c_error, 'bo-', label='C-норма')
plt.loglog(h, l2_error, 'rs-', label='L2-норма')

c_slope = np.polyfit(np.log(h), np.log(c_error), 1)[0]
l2_slope = np.polyfit(np.log(h), np.log(l2_error), 1)[0]

h_ref = np.array([h[0], h[-1]])
plt.loglog(h_ref, h_ref**2 * c_error[0]/h[0]**2, 'k--', label='O(h²)')

plt.grid(True)
plt.xlabel('Шаг сетки h')
plt.ylabel('Ошибка')
plt.title(f'Сходимость решения\nПорядок сходимости: C-норма ~ O(h^{c_slope:.2f}), L2-норма ~ O(h^{l2_slope:.2f})')
plt.legend()
plt.savefig('convergence.png', dpi=300)

plt.figure(figsize=(10, 6))
plt.loglog(n, assembly_time, 'go-', label='Время сборки')
plt.loglog(n, solution_time, 'mo-', label='Время решения')

n_ref = np.array([n[0], n[-1]])
plt.loglog(n_ref, n_ref * assembly_time[0]/n[0], 'k--', label='O(n)')
plt.loglog(n_ref, n_ref * np.log(n_ref) * solution_time[0]/(n[0] * np.log(n[0])), 'k-.', label='O(n log n)')

plt.grid(True)
plt.xlabel('Размер системы (количество узлов)')
plt.ylabel('Время (сек)')
plt.title('Зависимость времени от размера системы')
plt.legend()
plt.savefig('timing.png', dpi=300)

print("Графики сохранены в файлы convergence.png и timing.png")