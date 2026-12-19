pub const EPS: f64 = 1e-6;

pub type Mat2 = [[f64; 2]; 2];
pub type Vec3 = [f64; 3];

/// PROGRAM 8 (Minggu 10): Periksa syarat subruang pada sampel.
///
/// `in_set` adalah aturan keanggotaan himpunan bagian dari R^3.
/// Kembalikan `true` hanya jika ketiga syarat terpenuhi pada sampel:
/// 1. vektor nol anggota himpunan,
/// 2. untuk setiap pasangan sampel yang anggota, u + v juga anggota,
/// 3. untuk setiap skalar dan sampel yang anggota, k * u juga anggota.
///
/// Sampel yang bukan anggota diabaikan. Skalar `NaN` atau ±∞ membuat hasil `false`.
/// Hasil `true` hanya berlaku untuk sampel yang diperiksa.
pub fn is_subspace_under_samples(
    in_set: impl Fn(Vec3) -> bool,
    samples: &[Vec3],
    scalars: &[f64],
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

/// PROGRAM 10 (Minggu 12): Ortogonalisasi dan normalisasi Gram-Schmidt di R^3.
///
/// Kembalikan `[e1, e2, e3]` yang ortonormal dan menjangkau ruang yang sama
/// dengan vektor input, dengan `e1` sejajar `v1` dan `span(e1, e2) = span(v1, v2)`.
/// Tanda tiap vektor basis bebas.
/// Kembalikan `None` jika ada residual yang normanya <= EPS atau ada masukan
/// yang tidak berhingga.
pub fn gram_schmidt_3d(v1: Vec3, v2: Vec3, v3: Vec3) -> Option<[Vec3; 3]> {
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

/// PROGRAM 11 (Minggu 13): Transformasi linear pada vektor, T(v) = A v.
///
/// `col0` dan `col1` adalah kolom pertama dan kedua dari A.
pub fn apply_linear_transform(col0: [f64; 2], col1: [f64; 2], v: [f64; 2]) -> [f64; 2] {
    [
        col0[0] * v[0] + col1[0] * v[1],
        col0[1] * v[0] + col1[1] * v[1],
    ]
}

/// Transformasi linear pada ruang matriks 2 x 2, T(M) = A M B.
///
/// `a`, `m`, `b` disimpan baris per baris: `a[0]` adalah baris pertama A.
/// Perkalian dari kiri (A) dan dari kanan (B) keduanya diterapkan.
pub fn apply_matrix_operator(a: Mat2, m: Mat2, b: Mat2) -> Mat2 {
    mat2_mul(mat2_mul(a, m), b)
}

/// MINGGU 14: Nilai eigen matriks 2 x 2 dari persamaan karakteristik.
///
/// `det(A - lambda I) = lambda^2 - tr(A) lambda + det(A) = 0`.
/// Kembalikan `Some((kecil, besar))` terurut menaik. Diskriminan dalam toleransi
/// EPS dianggap nol. Kembalikan `None` jika nilai eigen kompleks atau masukan tak hingga.
pub fn eigenvalues_2x2(a: Mat2) -> Option<(f64, f64)> {
    if !is_finite_mat2(a) {
        return None;
    }
    let tr = a[0][0] + a[1][1];
    let diff = a[0][0] - a[1][1];
    let disc = diff * diff + 4.0 * a[0][1] * a[1][0];
    if !tr.is_finite() || !disc.is_finite() || disc < -EPS {
        return None;
    }
    if disc.abs() <= EPS {
        let l = normalize_zero(0.5 * tr);
        return l.is_finite().then_some((l, l));
    }
    let sqrt_disc = disc.sqrt();
    let l1 = normalize_zero(0.5 * (tr - sqrt_disc));
    let l2 = normalize_zero(0.5 * (tr + sqrt_disc));
    (l1.is_finite() && l2.is_finite()).then_some((l1, l2))
}

/// MINGGU 14: Satu vektor basis ruang eigen untuk `lambda`, yaitu penyelesaian
/// tak nol dari `(A - lambda I) x = 0`.
///
/// Kembalikan `None` jika `lambda` bukan nilai eigen dari A.
/// Kelipatan skalar tak nol dari vektor eigen juga merupakan jawaban yang benar.
pub fn eigenspace_basis_2x2(a: Mat2, lambda: f64) -> Option<[f64; 2]> {
    if !is_finite_mat2(a) || !lambda.is_finite() {
        return None;
    }
    let m00 = a[0][0] - lambda;
    let m01 = a[0][1];
    let m10 = a[1][0];
    let m11 = a[1][1] - lambda;
    let r0 = m00.hypot(m01);
    let r1 = m10.hypot(m11);

    let candidate = if r0.max(r1) <= EPS {
        [1.0, 0.0]
    } else if r0 >= r1 {
        [-m01 / r0, m00 / r0]
    } else {
        [-m11 / r1, m10 / r1]
    };

    verify_eigenvector(a, lambda, candidate, EPS).then_some([
        normalize_zero(candidate[0]),
        normalize_zero(candidate[1]),
    ])
}

/// MINGGU 14: Periksa apakah `v` bukan nol adalah vektor eigen untuk `lambda`.
///
/// Syaratnya `||v|| > EPS` dan `||A v - lambda v|| <= tol * ||v||`.
/// Di atas ambang norma tersebut, toleransi residu bersifat relatif terhadap
/// skala vektor. Kembalikan `false` jika ada masukan yang tidak berhingga
/// atau jika `tol < 0`.
pub fn verify_eigenvector(a: Mat2, lambda: f64, v: [f64; 2], tol: f64) -> bool {
    if !is_finite_mat2(a)
        || !lambda.is_finite()
        || !v[0].is_finite()
        || !v[1].is_finite()
        || !tol.is_finite()
        || tol < 0.0
    {
        return false;
    }

    let scale = v[0].abs().max(v[1].abs());
    if !scale.is_finite() || scale == 0.0 {
        return false;
    }

    let u = [v[0] / scale, v[1] / scale];
    let u_norm = u[0].hypot(u[1]);
    if scale <= EPS && scale * u_norm <= EPS {
        return false;
    }

    let r0 = a[0][0] * u[0] + a[0][1] * u[1] - lambda * u[0];
    let r1 = a[1][0] * u[0] + a[1][1] * u[1] - lambda * u[1];
    let r_norm = r0.hypot(r1);
    r_norm.is_finite() && r_norm <= tol * u_norm
}

fn dot3(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm3(v: Vec3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

fn is_finite_vec3(v: Vec3) -> bool {
    v.iter().all(|x| x.is_finite())
}

fn is_finite_mat2(a: Mat2) -> bool {
    a.iter().flatten().all(|x| x.is_finite())
}

fn mat2_mul(a: Mat2, b: Mat2) -> Mat2 {
    [
        [
            a[0][0] * b[0][0] + a[0][1] * b[1][0],
            a[0][0] * b[0][1] + a[0][1] * b[1][1],
        ],
        [
            a[1][0] * b[0][0] + a[1][1] * b[1][0],
            a[1][0] * b[0][1] + a[1][1] * b[1][1],
        ],
    ]
}

fn normalize_zero(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x }
}

#[cfg(test)]
mod tests;