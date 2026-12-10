use faer::Mat;

/// Small deterministic generator (SplitMix64), so that the matrices are reproducible
/// and no external dependency is needed.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform value in [0, 1).
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Number of vertices of the grid for parameter `k`: (2^k)^3 = 2^(3k).
pub fn grid_size(k: u32) -> usize {
    1usize << (3 * k)
}

/// Index of the vertex (x, y, z) in a grid of side `n`.
#[inline]
pub fn vertex_index(n: usize, x: usize, y: usize, z: usize) -> usize {
    x + n * y + n * n * z
}

/// Matrix describing the topology of a 3D grid built of hexahedral (cubic) elements.
///
/// The grid has `n = 2^k` vertices along every axis, so the matrix has `n^3 = 2^(3k)` rows
/// and columns. Row `i` corresponds to the vertex `i`; the nonzero entries of the row are
/// in the columns of the vertices that share a hexahedral element with it (the vertex
/// itself and up to 26 neighbours). The values are random and nonzero (uniform in [0.1, 1)).
pub fn generate_grid_matrix(k: u32, seed: u64) -> Mat<f64> {
    let n = 1usize << k;
    let size = grid_size(k);
    let mut rng = Rng::new(seed);
    let mut a = Mat::<f64>::zeros(size, size);

    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let row = vertex_index(n, x, y, z);
                for dz in -1i64..=1 {
                    for dy in -1i64..=1 {
                        for dx in -1i64..=1 {
                            let (nx, ny, nz) = (x as i64 + dx, y as i64 + dy, z as i64 + dz);
                            let inside = |c: i64| c >= 0 && c < n as i64;
                            if inside(nx) && inside(ny) && inside(nz) {
                                let col = vertex_index(n, nx as usize, ny as usize, nz as usize);
                                a.write(row, col, 0.1 + 0.9 * rng.next_f64());
                            }
                        }
                    }
                }
            }
        }
    }
    a
}

/// Number of nonzero entries of a dense matrix.
pub fn count_nonzeros(a: &Mat<f64>) -> usize {
    let mut count = 0;
    for j in 0..a.ncols() {
        for i in 0..a.nrows() {
            if a.read(i, j) != 0.0 {
                count += 1;
            }
        }
    }
    count
}

/// Random vector with entries uniform in [-1, 1).
pub fn random_vector(len: usize, seed: u64) -> Vec<f64> {
    let mut rng = Rng::new(seed);
    (0..len).map(|_| 2.0 * rng.next_f64() - 1.0).collect()
}
