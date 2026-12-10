use hmatrix_grid::matrix::{count_nonzeros, generate_grid_matrix, grid_size, vertex_index};

#[test]
fn grid_matrix_has_expected_size_and_pattern() {
    for k in [1u32, 2, 3] {
        let n = 1usize << k;
        let a = generate_grid_matrix(k, 1);
        assert_eq!(a.nrows(), grid_size(k));
        assert_eq!(a.nrows(), 1 << (3 * k));
        assert_eq!(a.ncols(), a.nrows());

        // per axis the vertices (i, j) with |i - j| <= 1: n + 2 (n - 1) pairs
        let per_axis = n + 2 * (n - 1);
        assert_eq!(count_nonzeros(&a), per_axis.pow(3));

        for j in 0..a.ncols() {
            for i in 0..a.nrows() {
                let v = a.read(i, j);
                assert!(v == 0.0 || (0.1..1.0).contains(&v));
            }
        }
    }
}

#[test]
fn nonzeros_only_between_neighbouring_vertices() {
    let k = 2;
    let n = 1usize << k;
    let a = generate_grid_matrix(k, 5);
    let coords = |i: usize| (i % n, (i / n) % n, i / (n * n));
    for i in 0..a.nrows() {
        for j in 0..a.ncols() {
            let (p, q) = (coords(i), coords(j));
            let near = p.0.abs_diff(q.0) <= 1 && p.1.abs_diff(q.1) <= 1 && p.2.abs_diff(q.2) <= 1;
            assert_eq!(a.read(i, j) != 0.0, near, "entry ({i}, {j})");
        }
    }
    assert_eq!(vertex_index(n, 1, 2, 3), 1 + 2 * n + 3 * n * n);
}

#[test]
fn generator_is_deterministic() {
    let a = generate_grid_matrix(2, 42);
    let b = generate_grid_matrix(2, 42);
    let c = generate_grid_matrix(2, 43);
    let mut same_ab = true;
    let mut same_ac = true;
    for i in 0..a.nrows() {
        for j in 0..a.ncols() {
            same_ab &= a.read(i, j) == b.read(i, j);
            same_ac &= a.read(i, j) == c.read(i, j);
        }
    }
    assert!(same_ab);
    assert!(!same_ac);
}
