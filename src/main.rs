use std::fs::File;
use std::io::Write;
use std::error::Error;

/// Точное решение уравнения Лапласа
/// Вариант 10: u = 1/(x² + 10)
fn exact_solution(x: f64) -> f64 {
    1.0 / (x.powi(2) + 10.0)
}

/// Вторая производная точного решения
/// u'' = 2*(3*x²-10)/(x²+10)³
fn second_derivative(x: f64) -> f64 {
    let denom = (x.powi(2) + 10.0).powi(3);
    2.0 * (3.0 * x.powi(2) - 10.0) / denom
}

/// Правая часть уравнения -u'' = f
/// f = -u''
fn source_term(x: f64) -> f64 {
    -second_derivative(x)
}

/// Решение методом прогонки (алгоритм Томаса)
fn thomas_algorithm(a: &Vec<f64>, b: &Vec<f64>, c: &Vec<f64>, d: &Vec<f64>) -> Vec<f64> {
    let n = d.len();
    let mut alpha = vec![0.0; n];
    let mut beta = vec![0.0; n];
    let mut solution = vec![0.0; n];

    // Прямой ход
    alpha[0] = c[0] / b[0];
    beta[0] = d[0] / b[0];

    for i in 1..n {
        let denominator = b[i] - a[i] * alpha[i-1];
        alpha[i] = if i < n-1 { c[i] / denominator } else { 0.0 };
        beta[i] = (d[i] - a[i] * beta[i-1]) / denominator;
    }

    // Обратный ход
    solution[n-1] = beta[n-1];

    for i in (0..n-1).rev() {
        solution[i] = beta[i] - alpha[i] * solution[i+1];
    }

    solution
}

/// Норма C (максимум абсолютной ошибки)
fn c_norm(numerical: &Vec<f64>, exact: &Vec<f64>) -> f64 {
    numerical.iter().zip(exact.iter())
        .map(|(u_num, u_exact)| (u_num - u_exact).abs())
        .fold(0.0, |max_err, err| max_err.max(err))
}

/// Норма L2 (дискретный аналог)
fn l2_norm(numerical: &Vec<f64>, exact: &Vec<f64>, h: f64) -> f64 {
    let squared_sum: f64 = numerical.iter().zip(exact.iter())
        .map(|(u_num, u_exact)| (u_num - u_exact).powi(2))
        .sum();

    (h * squared_sum).sqrt()
}

/// Решение краевой задачи Дирихле для уравнения Лапласа
fn solve_laplace_1d(n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let h = 1.0 / (n as f64);

    // Создание сетки
    let mut x = Vec::with_capacity(n+1);
    for i in 0..=n {
        x.push(i as f64 * h);
    }

    // Граничные условия
    let a = exact_solution(0.0);
    let b = exact_solution(1.0);

    // Коэффициенты трехдиагональной матрицы
    let mut diag_lower = vec![0.0; n-1]; // a - нижняя диагональ
    let mut diag_main = vec![0.0; n-1];  // b - главная диагональ
    let mut diag_upper = vec![0.0; n-1]; // c - верхняя диагональ
    let mut rhs = vec![0.0; n-1];        // d - правая часть

    // Заполнение матрицы и правой части
    for i in 0..n-1 {
        let x_i = x[i+1];

        diag_lower[i] = -1.0 / h.powi(2);
        diag_main[i] = 2.0 / h.powi(2);
        diag_upper[i] = -1.0 / h.powi(2);

        // Правая часть уравнения
        rhs[i] = source_term(x_i);
    }

    // Учет граничных условий
    rhs[0] += a / h.powi(2);
    rhs[n-2] += b / h.powi(2);

    // Решение системы методом прогонки
    let inner_solution = thomas_algorithm(&diag_lower, &diag_main, &diag_upper, &rhs);

    // Формирование полного решения (включая граничные точки)
    let mut numerical_solution = vec![a];
    numerical_solution.extend(inner_solution);
    numerical_solution.push(b);

    // Точное решение
    let exact_solution_vec: Vec<f64> = x.iter().map(|&x_i| exact_solution(x_i)).collect();

    (x, numerical_solution, exact_solution_vec)
}

/// Сохранение результатов в файл
fn save_results(
    x: &Vec<f64>,
    numerical: &Vec<f64>,
    exact: &Vec<f64>,
    n: usize,
    filename: &str
) -> Result<(), Box<dyn Error>> {
    let mut file = File::create(filename)?;

    writeln!(file, "x,numerical,exact,error")?;

    for i in 0..=n {
        let error = (numerical[i] - exact[i]).abs();
        writeln!(file, "{},{},{},{}", x[i], numerical[i], exact[i], error)?;
    }

    Ok(())
}

/// Анализ сходимости
fn convergence_analysis() -> Result<(), Box<dyn Error>> {
    let grid_sizes = [10, 20, 40, 80, 160, 320, 640];
    let mut c_errors = Vec::with_capacity(grid_sizes.len());
    let mut l2_errors = Vec::with_capacity(grid_sizes.len());
    let mut h_values = Vec::with_capacity(grid_sizes.len());

    let mut convergence_file = File::create("convergence.csv")?;
    writeln!(convergence_file, "n,h,c_norm,l2_norm")?;

    for &n in &grid_sizes {
        let h = 1.0 / (n as f64);
        let (_, numerical, exact) = solve_laplace_1d(n);

        let c_error = c_norm(&numerical, &exact);
        let l2_error = l2_norm(&numerical, &exact, h);

        h_values.push(h);
        c_errors.push(c_error);
        l2_errors.push(l2_error);

        writeln!(convergence_file, "{},{},{},{}", n, h, c_error, l2_error)?;

        // Сохранить решение для каждой сетки
        let filename = format!("solution_n{}.csv", n);
        let (x, numerical, exact) = solve_laplace_1d(n);
        save_results(&x, &numerical, &exact, n, &filename)?;
    }

    // Вычисление порядка сходимости
    println!("Grid Size | h      | C-error  | Rate    | L2-error | Rate");
    println!("-----------------------------------------------------------");

    for i in 1..grid_sizes.len() {
        let c_rate = (c_errors[i-1] / c_errors[i]).log2();
        let l2_rate = (l2_errors[i-1] / l2_errors[i]).log2();

        println!(
            "{:8} | {:.6} | {:.6} | {:.4} | {:.6} | {:.4}",
            grid_sizes[i],
            h_values[i],
            c_errors[i],
            c_rate,
            l2_errors[i],
            l2_rate
        );
    }

    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    println!("Решение одномерного уравнения Лапласа");
    println!("Вариант 10: u = 1/(x² + 10)");

    // Выполнить анализ сходимости
    convergence_analysis()?;

    // Сгенерировать более детальное решение для графиков
    let n_detailed = 100;
    let (x, numerical, exact) = solve_laplace_1d(n_detailed);
    save_results(&x, &numerical, &exact, n_detailed, "solution_detailed.csv")?;

    println!("Все результаты сохранены в CSV файлы.");
    Ok(())
}