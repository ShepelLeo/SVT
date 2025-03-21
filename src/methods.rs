pub fn tri_matrix_algorithm(matrix: Vec<f64>, image: Vec<f64>, dim: usize) -> Vec<f64> {
    //forward stroke
    let (mut y, mut alpha, mut betta) = (vec![0.0; dim], vec![0.0; dim], vec![0.0; dim]);
    y[0] = matrix[0];
    alpha[0] = -matrix[1]/y[0];
    betta[0] = image[0]/y[0];

    for i in 1..dim {
        let a_i = matrix[dim * i + i - 1];
        let b_i = matrix[dim * i + i];
        let c_i = if i == dim - 1 {0.0} else {matrix[dim * i + i + 1]};
        y[i] = b_i + a_i * alpha[i - 1];
        alpha[i] = - c_i / y[i];
        betta[i] = (image[i] - a_i * betta[i - 1]) / y[i];
    }
    //backward stroke
    let mut solution = vec![0.0; dim];
    solution[dim - 1] = betta[dim - 1];
    for i in 2..=dim {
        solution[dim - i] = alpha[dim - i] * solution[dim - i + 1] + betta[dim - i];
    }
    solution
}