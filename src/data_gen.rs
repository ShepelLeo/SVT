use std::f64::consts::PI;

pub fn f(x: f64) -> f64 {
    -(PI * PI) * (x.sin() * x.sin()) * (PI * x.cos()).sin() - PI * x.cos() * (PI * x.cos()).cos()
}

pub fn gen_second_dif_derivative(mut dim: usize) -> Vec<f64> {
    let dim_temp = dim as f64;
    dim -=1 ;
    let mut matrix = vec![0.0; dim * dim];
    matrix[0] = 2.0;
    for i in 1..dim {
        matrix[i * dim + i] = 2.0 * (dim_temp * dim_temp);
        matrix[i * dim + i - 1] = -1.0 * (dim_temp * dim_temp);
        matrix[(i - 1) * dim + i] = -1.0 * (dim_temp * dim_temp);
    }
    matrix
}

pub fn gen_grid_by_func(dim:usize) -> Vec<f64> {
    let mut image: Vec<f64> = vec![];
    for i in 1..dim {
        let f_x = -f((1.0 / dim as f64) * i as f64);
        image.push(f_x);
    }
    image[0] += 0.0 * ((dim + 1) * (dim + 1)) as f64;
    image[dim - 2] = 1.0 * ((dim + 1) * (dim + 1)) as f64;
    image
}