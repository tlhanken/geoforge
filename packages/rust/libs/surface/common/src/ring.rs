//! Linear systems on a latitude–longitude grid, whose rows close round the world.

/// Weights on a cell's neighbourhood, `[row − 1, row, row + 1][column − 1, column, column + 1]`.
pub type Stencil = [[f64; 3]; 3];

/// Solve the nine-point system `s` for right-hand side `b`: column by column round the world,
/// each column written in terms of the next one and of the last, which closes the ring.
#[must_use]
pub fn solve(width: usize, s: &[Stencil], b: &[f64]) -> Vec<f64> {
    let (n, last) = (s.len() / width, width - 1);
    // One column's coupling to the column `j − 1` beside it, times a matrix `cols` wide.
    let times = |x: usize, j: usize, m: &[f64], cols: usize, out: &mut [f64], stride: usize, by: f64| {
        for y in 0..n {
            for (k, w) in s[y * width + x].iter().enumerate().filter(|(k, _)| (1..=n).contains(&(y + k))) {
                let from = (y + k - 1) * cols;
                out[y * stride..][..cols].iter_mut().zip(&m[from..from + cols]).for_each(|(o, v)| *o += by * w[j] * v);
            }
        }
    };
    let mut unit = vec![0.0; n * n];
    (0..n).for_each(|y| unit[y * n + y] = 1.0);
    // Rows of `[own column | next | last | right-hand side]`.
    let wide = 3 * n + 1;
    let system = |x: usize| {
        let mut m = vec![0.0; n * wide];
        times(x, 1, &unit, n, &mut m, wide, 1.0);
        (0..n).for_each(|y| m[y * wide + 3 * n] = b[y * width + x]);
        m
    };
    // Column x = its last entry − next · (column x + 1) − last · (column `last`).
    let mut steps: Vec<Vec<f64>> = Vec::with_capacity(last);
    for x in 0..last {
        let mut m = system(x);
        times(x, 2, &unit, n, &mut m[n..], wide, 1.0);
        if let Some(before) = steps.last() {
            let tail = 2 * n + 1;
            let part = |from: usize, cols: usize| (0..n).flat_map(|y| before[y * tail + from..][..cols].to_vec()).collect::<Vec<f64>>();
            times(x, 0, &part(0, n), n, &mut m, wide, -1.0);
            times(x, 0, &part(n, n + 1), n + 1, &mut m[2 * n..], wide, -1.0);
        } else {
            times(x, 0, &unit, n, &mut m[2 * n..], wide, 1.0);
        }
        steps.push(eliminate(&mut m, n, wide));
    }
    // Backwards: every column in terms of the last alone, `[last | right-hand side]`.
    let tail = 2 * n + 1;
    let mut ring: Vec<Vec<f64>> = vec![Vec::new(); last];
    for x in (0..last).rev() {
        let step = &steps[x];
        let mut r: Vec<f64> = (0..n).flat_map(|y| step[y * tail + n..][..=n].to_vec()).collect();
        for y in 0..n {
            for k in 0..n {
                let w = step[y * tail + k];
                if x + 1 == last {
                    r[y * (n + 1) + k] += w;
                } else {
                    r[y * (n + 1)..][..=n].iter_mut().zip(&ring[x + 1][k * (n + 1)..]).for_each(|(o, v)| *o -= w * v);
                }
            }
        }
        ring[x] = r;
    }
    let mut m = system(last);
    let mut close = vec![0.0; n * (n + 1)];
    times(last, 0, &ring[last - 1], n + 1, &mut close, n + 1, -1.0);
    times(last, 2, &ring[0], n + 1, &mut close, n + 1, -1.0);
    for y in 0..n {
        (0..n).for_each(|k| m[y * wide + k] += close[y * (n + 1) + k]);
        m[y * wide + 3 * n] += close[y * (n + 1) + n];
    }
    let end = eliminate(&mut m, n, wide);
    let closing: Vec<f64> = (0..n).map(|y| end[y * tail + 2 * n]).collect();
    (0..s.len())
        .map(|i| {
            let (y, x) = (i / width, i % width);
            let Some(r) = ring.get(x) else { return closing[y] };
            let row = &r[y * (n + 1)..][..=n];
            row[n] - row[..n].iter().zip(&closing).map(|(a, b)| a * b).sum::<f64>()
        })
        .collect()
}

/// Gauss–Jordan elimination with row exchange of the `n` rows of `m`, each `wide` long: what
/// is right of the square, times the square's inverse.
fn eliminate(m: &mut [f64], n: usize, wide: usize) -> Vec<f64> {
    for k in 0..n {
        let best = (k..n).max_by(|&p, &q| m[p * wide + k].abs().total_cmp(&m[q * wide + k].abs())).unwrap_or(k);
        if best != k {
            let (upper, lower) = m.split_at_mut(best * wide);
            upper[k * wide..][..wide].swap_with_slice(&mut lower[..wide]);
        }
        let scale = 1.0 / m[k * wide + k];
        let pivot: Vec<f64> = m[k * wide + k..(k + 1) * wide].iter().map(|v| v * scale).collect();
        for (y, row) in m.chunks_exact_mut(wide).enumerate() {
            let w = row[k];
            if y == k {
                row[k..].copy_from_slice(&pivot);
            } else if w != 0.0 {
                row[k..].iter_mut().zip(&pivot).for_each(|(v, p)| *v -= w * p);
            }
        }
    }
    m.chunks_exact(wide).flat_map(|row| row[n..].to_vec()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-COMMON-RING-001"))]
    fn the_ring_of_columns_is_solved() {
        let (width, height) = (12, 6);
        let odd = |i: usize| (i as f64 * 1.7).sin();
        let s: Vec<Stencil> = (0..width * height)
            .map(|i| {
                let mut w = [[0.0; 3]; 3];
                (0..9).for_each(|k| w[k / 3][k % 3] = 0.5 * odd(9 * i + k));
                w[1][1] = 6.0;
                w
            })
            .collect();
        let b: Vec<f64> = (0..width * height).map(|i| odd(i + 5)).collect();
        let p = solve(width, &s, &b);
        for (i, want) in b.iter().enumerate() {
            let (y, x) = (i / width, i % width);
            let got: f64 = (0..9).filter(|k| (1..=height).contains(&(y + k / 3))).map(|k| s[i][k / 3][k % 3] * p[(y + k / 3 - 1) * width + (x + width + k % 3 - 1) % width]).sum();
            assert!((got - want).abs() < 1e-9, "cell {i}: {got} for {want}");
        }
    }
}
