pub const EPS: f64 = 1e-6;

pub type Mat2 = [[f64; 2]; 2];
pub type Vec3 = [f64; 3];

pub fn is_subspace_under_samples(
    _in_set: impl Fn(Vec3) -> bool,
    _samples: &[Vec3],
    _scalars: &[f64],
) -> bool {
    if scalars.iter().any(|k| !k.is_finite()) {
        return false;
    }
    if !in_set([0.0, 0.0, 0.0]) {
        return false;
    }

    let members: Vec<Vec3> = samples.iter().copied().filter(|&v| in_set(v)).collect();

    for (i, &u) in members.iter().enumerate() {
        for &v in &members[i..] {
            let sum = [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
            if !in_set(sum) {
                return false;
            }
        }
        for &k in scalars {
            let scaled = [k * u[0], k * u[1], k * u[2]];
            if !in_set(scaled) {
                return false;
            }
        }
    }

    true
}

pub fn gram_schmidt_3d(_v1: Vec3, _v2: Vec3, _v3: Vec3) -> Option<[Vec3; 3]> {
    let inputs = [v1, v2, v3];
    if inputs.iter().any(|v| !is_finite_vec3(*v)) {
        return None;
    }

    let mut basis: [Vec3; 3] = [[0.0; 3]; 3];
    for (i, &v) in inputs.iter().enumerate() {
        let mut w = v;
        for &e in &basis[..i] {
            let proj = dot3(w, e);
            w = [w[0] - proj * e[0], w[1] - proj * e[1], w[2] - proj * e[2]];
        }
        let n = norm3(w);
        if !n.is_finite() || n <= EPS {
            return None;
        }
        let e = [w[0] / n, w[1] / n, w[2] / n];
        if !is_finite_vec3(e) {
            return None;
        }
        basis[i] = e;
    }

    Some(basis)
}

pub fn apply_linear_transform(_col0: [f64; 2], _col1: [f64; 2], _v: [f64; 2]) -> [f64; 2] {
    [
        col0[0] * v[0] + col1[0] * v[1],
        col0[1] * v[0] + col1[1] * v[1],
    ]
}

pub fn apply_matrix_operator(_a: Mat2, _m: Mat2, _b: Mat2) -> Mat2 {
    mat2_mul(mat2_mul(a, m), b)
}

/// MINGGU 14: Nilai eigen matriks 2 x 2 dari persamaan karakteristik.
///
/// `det(A - lambda I) = lambda^2 - tr(A) lambda + det(A) = 0`.
/// Kembalikan `Some((kecil, besar))` terurut menaik. Diskriminan dalam toleransi
/// EPS dianggap nol. Kembalikan `None` jika nilai eigen kompleks atau masukan tak hingga.
pub fn eigenvalues_2x2(_a: Mat2) -> Option<(f64, f64)> {
    todo!("Hitung trace dan determinan, lalu selesaikan persamaan kuadratnya.")
}

/// MINGGU 14: Satu vektor basis ruang eigen untuk `lambda`, yaitu penyelesaian
/// tak nol dari `(A - lambda I) x = 0`.
///
/// Kembalikan `None` jika `lambda` bukan nilai eigen dari A.
/// Kelipatan skalar tak nol dari vektor eigen juga merupakan jawaban yang benar.
pub fn eigenspace_basis_2x2(_a: Mat2, _lambda: f64) -> Option<[f64; 2]> {
    todo!("Bentuk A - lambda I, lalu cari satu penyelesaian tak nol.")
}

/// MINGGU 14: Periksa apakah `v` bukan nol adalah vektor eigen untuk `lambda`.
///
/// Syaratnya `||v|| > EPS` dan `||A v - lambda v|| <= tol * ||v||`.
/// Di atas ambang norma tersebut, toleransi residu bersifat relatif terhadap
/// skala vektor. Kembalikan `false` jika ada masukan yang tidak berhingga
/// atau jika `tol < 0`.
pub fn verify_eigenvector(_a: Mat2, _lambda: f64, _v: [f64; 2], _tol: f64) -> bool {
    todo!("Periksa ||A v - lambda v|| relatif terhadap ||v||.")
}

#[cfg(test)]
mod tests;
