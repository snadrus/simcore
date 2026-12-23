// SPDX-License-Identifier: MIT OR Apache-2.0

//! Deterministic SPD solvers: skyline LDLᵀ, Jacobi PCG, and SSOR PCG.
//!
//! Off-diagonal entries are stored once in the lower triangle (`row >= col`)
//! and mirrored when a full matrix is required. Pivot and matvec loops run in
//! increasing index order.

use std::collections::VecDeque;

use serde::{Deserialize, Serialize};

use crate::cancel::CancelToken;
use crate::error::{SimError, SimResult};

/// Maximum skyline entries (lower triangle, including fill-free envelope).
pub const SKYLINE_ENTRY_LIMIT: usize = 8_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolverKind {
    SkylineLdlt,
    PcgJacobi,
    PcgSsor,
}

impl SolverKind {
    pub fn parse(text: &str) -> SimResult<Self> {
        match text {
            "skyline_ldlt" => Ok(Self::SkylineLdlt),
            "pcg_jacobi" => Ok(Self::PcgJacobi),
            "pcg_ssor" => Ok(Self::PcgSsor),
            other => Err(SimError::new(format!(
                "unknown solver '{other}', expected skyline_ldlt, pcg_jacobi, or pcg_ssor"
            ))),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::SkylineLdlt => "skyline_ldlt",
            Self::PcgJacobi => "pcg_jacobi",
            Self::PcgSsor => "pcg_ssor",
        }
    }
}

/// SSOR relaxation. 1 is symmetric Gauss–Seidel, which stays SPD for an SPD matrix.
pub const SSOR_OMEGA: f64 = 1.0;

#[derive(Clone)]
struct Skyline {
    n: usize,
    left: Vec<usize>,
    off: Vec<usize>,
    a: Vec<f64>,
}

impl Skyline {
    fn from_lower(n: usize, lower: &[(u32, u32, f64)]) -> SimResult<Self> {
        let mut left = vec![usize::MAX; n];
        for &(i, j, _) in lower {
            let (i, j) = (i as usize, j as usize);
            if i < j || i >= n || j >= n {
                return Err(SimError::new("skyline entry is outside the lower triangle"));
            }
            left[i] = left[i].min(j);
        }
        for i in 0..n {
            if left[i] == usize::MAX {
                left[i] = i;
            }
        }
        let mut off = vec![0usize; n];
        let mut cursor = 0usize;
        for i in 0..n {
            off[i] = cursor;
            cursor += i - left[i] + 1;
        }
        if cursor > SKYLINE_ENTRY_LIMIT {
            return Err(SimError::new(format!(
                "skyline envelope has {cursor} entries, limit is {SKYLINE_ENTRY_LIMIT}; use solver pcg_ssor"
            )));
        }
        let mut a = vec![0.0; cursor];
        for &(i, j, v) in lower {
            let i = i as usize;
            let j = j as usize;
            a[off[i] + (j - left[i])] += v;
        }
        Ok(Self { n, left, off, a })
    }

    fn get(&self, i: usize, j: usize) -> f64 {
        if j < self.left[i] || j > i {
            0.0
        } else {
            self.a[self.off[i] + (j - self.left[i])]
        }
    }

    fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[self.off[i] + (j - self.left[i])] = v;
    }

    fn factor_ldlt(&mut self, cancel: &CancelToken) -> SimResult<Vec<f64>> {
        let n = self.n;
        let mut d = vec![0.0; n];
        for i in 0..n {
            if i % 32 == 0 {
                cancel.check()?;
            }
            for j in self.left[i]..i {
                let mut sum = 0.0;
                let k0 = self.left[i].max(self.left[j]);
                for k in k0..j {
                    sum += self.get(i, k) * d[k] * self.get(j, k);
                }
                let lij = (self.get(i, j) - sum) / d[j];
                self.set(i, j, lij);
            }
            let mut sum = 0.0;
            for k in self.left[i]..i {
                let lik = self.get(i, k);
                sum += lik * lik * d[k];
            }
            let aii = self.get(i, i);
            let di = aii - sum;
            if !(di.is_finite() && di > 0.0) || di < 1e-14 * aii.abs().max(1.0) {
                return Err(SimError::new(
                    "stiffness matrix is not positive definite; check constraints and element quality",
                ));
            }
            d[i] = di;
            self.set(i, i, di);
        }
        Ok(d)
    }

    fn solve(&self, d: &[f64], b: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut y = b.to_vec();
        for i in 0..n {
            let mut sum = y[i];
            for k in self.left[i]..i {
                sum -= self.get(i, k) * y[k];
            }
            y[i] = sum;
        }
        for i in 0..n {
            y[i] /= d[i];
        }
        for i in (0..n).rev() {
            let xi = y[i];
            for k in self.left[i]..i {
                y[k] -= self.get(i, k) * xi;
            }
        }
        y
    }
}

struct Csr {
    n: usize,
    rp: Vec<usize>,
    ci: Vec<u32>,
    v: Vec<f64>,
    diag: Vec<f64>,
}

impl Csr {
    fn from_lower(n: usize, lower: &[(u32, u32, f64)]) -> Self {
        let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n];
        for &(i, j, v) in lower {
            if v == 0.0 {
                continue;
            }
            rows[i as usize].push((j, v));
            if i != j {
                rows[j as usize].push((i, v));
            }
        }
        let mut rp = Vec::with_capacity(n + 1);
        let mut ci = Vec::new();
        let mut val = Vec::new();
        let mut diag = vec![0.0; n];
        rp.push(0);
        for (i, mut row) in rows.into_iter().enumerate() {
            row.sort_by(|a, b| a.0.cmp(&b.0));
            let mut acc: Vec<(u32, f64)> = Vec::new();
            for (c, v) in row {
                if let Some(last) = acc.last_mut() {
                    if last.0 == c {
                        last.1 += v;
                        continue;
                    }
                }
                acc.push((c, v));
            }
            for (c, v) in acc {
                if c as usize == i {
                    diag[i] = v;
                }
                ci.push(c);
                val.push(v);
            }
            rp.push(ci.len());
        }
        Self {
            n,
            rp,
            ci,
            v: val,
            diag,
        }
    }

    fn mul(&self, x: &[f64], y: &mut [f64]) {
        for i in 0..self.n {
            let mut s = 0.0;
            for k in self.rp[i]..self.rp[i + 1] {
                s += self.v[k] * x[self.ci[k] as usize];
            }
            y[i] = s;
        }
    }
}

#[allow(dead_code)]
pub fn solve_lower(
    n: usize,
    lower: &[(u32, u32, f64)],
    rhs: &[f64],
    kind: SolverKind,
) -> SimResult<Vec<f64>> {
    solve_lower_cancellable(n, lower, rhs, kind, CancelToken::never())
}

pub fn solve_lower_cancellable(
    n: usize,
    lower: &[(u32, u32, f64)],
    rhs: &[f64],
    kind: SolverKind,
    cancel: &CancelToken,
) -> SimResult<Vec<f64>> {
    cancel.check()?;
    if rhs.len() != n {
        return Err(SimError::new(
            "right-hand side length does not match the system",
        ));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    match kind {
        SolverKind::SkylineLdlt => {
            let mut sky = Skyline::from_lower(n, lower)?;
            let d = sky.factor_ldlt(cancel)?;
            cancel.check()?;
            Ok(sky.solve(&d, rhs))
        }
        SolverKind::PcgJacobi => pcg(&Csr::from_lower(n, lower), rhs, false, cancel),
        SolverKind::PcgSsor => pcg(&Csr::from_lower(n, lower), rhs, true, cancel),
    }
}

fn pcg(a: &Csr, b: &[f64], ssor: bool, cancel: &CancelToken) -> SimResult<Vec<f64>> {
    let n = a.n;
    for (i, &d) in a.diag.iter().enumerate() {
        if !(d.is_finite() && d > 0.0) {
            return Err(SimError::new(format!(
                "PCG diagonal {i} is not positive; the matrix is not SPD or a dof is unconstrained"
            )));
        }
    }
    let mut x = vec![0.0; n];
    let mut r = b.to_vec();
    let mut z = vec![0.0; n];
    precondition(a, &r, &mut z, ssor);
    let mut p = z.clone();
    let mut rho = dot(&r, &z);
    let bnorm = dot(b, b).sqrt().max(1e-30);
    let mut ap = vec![0.0; n];
    let max_iter = (20 * n).max(200);
    let tol = 1e-10;
    for _ in 0..max_iter {
        cancel.check()?;
        if dot(&r, &r).sqrt() <= tol * bnorm {
            return Ok(x);
        }
        a.mul(&p, &mut ap);
        let denom = dot(&p, &ap);
        if !(denom.is_finite() && denom > 0.0) {
            return Err(SimError::new("PCG lost positive definiteness"));
        }
        let alpha = rho / denom;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        precondition(a, &r, &mut z, ssor);
        let rho_new = dot(&r, &z);
        if rho.abs() < 1e-30 {
            return Err(SimError::new("PCG breakdown"));
        }
        let beta = rho_new / rho;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rho = rho_new;
    }
    let rel = dot(&r, &r).sqrt() / bnorm;
    if rel <= tol {
        Ok(x)
    } else {
        Err(SimError::new(format!(
            "PCG did not converge in {max_iter} iterations, relative residual {rel:.3e}"
        )))
    }
}

fn precondition(a: &Csr, r: &[f64], z: &mut [f64], ssor: bool) {
    if !ssor {
        for i in 0..a.n {
            z[i] = r[i] / a.diag[i];
        }
        return;
    }
    let omega = SSOR_OMEGA;
    let scale = omega * (2.0 - omega);
    let mut y = vec![0.0; a.n];
    for i in 0..a.n {
        let mut sum = 0.0;
        for k in a.rp[i]..a.rp[i + 1] {
            let j = a.ci[k] as usize;
            if j < i {
                sum += a.v[k] * y[j];
            }
        }
        y[i] = (scale * r[i] - omega * sum) / a.diag[i];
    }
    for i in (0..a.n).rev() {
        let mut sum = 0.0;
        for k in a.rp[i]..a.rp[i + 1] {
            let j = a.ci[k] as usize;
            if j > i {
                sum += a.v[k] * z[j];
            }
        }
        z[i] = y[i] - omega * sum / a.diag[i];
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..a.len() {
        s += a[i] * b[i];
    }
    s
}

pub fn coalesce_lower(mut trips: Vec<(u32, u32, f64)>) -> Vec<(u32, u32, f64)> {
    if trips.is_empty() {
        return trips;
    }
    trips.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<(u32, u32, f64)> = Vec::with_capacity(trips.len());
    for (i, j, v) in trips {
        if let Some(last) = out.last_mut() {
            if last.0 == i && last.1 == j {
                last.2 += v;
                continue;
            }
        }
        out.push((i, j, v));
    }
    out.retain(|(_, _, v)| *v != 0.0);
    out
}

/// Average the two triangles of a full matrix into a lower triangle.
pub fn symmetrize_lower(full: &[(u32, u32, f64)]) -> Vec<(u32, u32, f64)> {
    let mut trips = Vec::with_capacity(full.len());
    for &(i, j, v) in full {
        if i == j {
            trips.push((i, j, v));
        } else if i > j {
            trips.push((i, j, 0.5 * v));
        } else {
            trips.push((j, i, 0.5 * v));
        }
    }
    coalesce_lower(trips)
}

pub fn rcm_order(adj: &[Vec<u32>]) -> Vec<usize> {
    let n = adj.len();
    let mut seen = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let mut remaining = n;
    while remaining > 0 {
        let mut start = 0usize;
        let mut best = usize::MAX;
        let mut found = false;
        for i in 0..n {
            if seen[i] {
                continue;
            }
            let degree = adj[i].len();
            if !found || degree < best || (degree == best && i < start) {
                best = degree;
                start = i;
                found = true;
            }
        }
        let mut comp = Vec::new();
        let mut queue = VecDeque::new();
        queue.push_back(start);
        seen[start] = true;
        while let Some(u) = queue.pop_front() {
            comp.push(u);
            let mut nbrs = Vec::new();
            for &v in &adj[u] {
                let v = v as usize;
                if !seen[v] {
                    nbrs.push(v);
                }
            }
            nbrs.sort_by(|a, b| adj[*a].len().cmp(&adj[*b].len()).then(a.cmp(b)));
            for v in nbrs {
                if !seen[v] {
                    seen[v] = true;
                    queue.push_back(v);
                }
            }
        }
        comp.reverse();
        remaining -= comp.len();
        order.extend(comp);
    }
    order
}

pub fn matvec_residual(n: usize, lower: &[(u32, u32, f64)], x: &[f64], rhs: &[f64]) -> f64 {
    let a = Csr::from_lower(n, lower);
    let mut ax = vec![0.0; n];
    a.mul(x, &mut ax);
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..n {
        let r = ax[i] - rhs[i];
        num += r * r;
        den += rhs[i] * rhs[i];
    }
    let den = den.sqrt().max(1e-30);
    num.sqrt() / den
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
        let n = b.len();
        for k in 0..n {
            let mut piv = k;
            let mut best = a[k][k].abs();
            for i in (k + 1)..n {
                let v = a[i][k].abs();
                if v > best {
                    best = v;
                    piv = i;
                }
            }
            a.swap(k, piv);
            b.swap(k, piv);
            let diag = a[k][k];
            for i in (k + 1)..n {
                let f = a[i][k] / diag;
                for j in k..n {
                    a[i][j] -= f * a[k][j];
                }
                b[i] -= f * b[k];
            }
        }
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let mut s = b[i];
            for j in (i + 1)..n {
                s -= a[i][j] * x[j];
            }
            x[i] = s / a[i][i];
        }
        x
    }

    fn sample_system() -> (Vec<(u32, u32, f64)>, Vec<f64>, Vec<f64>) {
        // SPD tridiagonal, solution [1, 2, 3, 4, 5].
        let n = 5usize;
        let mut full = vec![vec![0.0; n]; n];
        for i in 0..n {
            full[i][i] = 4.0;
            if i + 1 < n {
                full[i][i + 1] = -1.0;
                full[i + 1][i] = -1.0;
            }
        }
        let x_true: Vec<f64> = (1..=n).map(|v| v as f64).collect();
        let mut b = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                b[i] += full[i][j] * x_true[j];
            }
        }
        let mut lower = Vec::new();
        for i in 0..n {
            for j in 0..=i {
                if full[i][j] != 0.0 {
                    lower.push((i as u32, j as u32, full[i][j]));
                }
            }
        }
        (lower, b, x_true)
    }

    #[test]
    fn skyline_and_pcg_match_the_dense_solution() {
        let (lower, b, x_true) = sample_system();
        for kind in [
            SolverKind::SkylineLdlt,
            SolverKind::PcgJacobi,
            SolverKind::PcgSsor,
        ] {
            let x = solve_lower(5, &lower, &b, kind).unwrap();
            for i in 0..5 {
                assert!(
                    (x[i] - x_true[i]).abs() < 1e-8,
                    "{kind:?} dof {i}: {} vs {}",
                    x[i],
                    x_true[i]
                );
            }
            let mut dense = vec![vec![0.0; 5]; 5];
            for &(i, j, v) in &lower {
                dense[i as usize][j as usize] = v;
                dense[j as usize][i as usize] = v;
            }
            let xd = dense_solve(dense, b.clone());
            for i in 0..5 {
                assert!((x[i] - xd[i]).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn two_runs_are_bit_identical() {
        let (lower, b, _) = sample_system();
        let a = solve_lower(5, &lower, &b, SolverKind::SkylineLdlt).unwrap();
        let c = solve_lower(5, &lower, &b, SolverKind::SkylineLdlt).unwrap();
        for i in 0..a.len() {
            assert_eq!(a[i].to_bits(), c[i].to_bits());
        }
    }

    fn wide_system(n: usize) -> (Vec<(u32, u32, f64)>, Vec<f64>) {
        let mut lower = Vec::new();
        let mut b = vec![0.0; n];
        for i in 0..n {
            lower.push((i as u32, i as u32, 4.0));
            if i + 1 < n {
                lower.push(((i + 1) as u32, i as u32, -1.0));
            }
            b[i] = 1.0;
        }
        (lower, b)
    }

    #[test]
    fn skyline_cancels_during_factorization() {
        let (lower, b) = wide_system(96);
        let open = solve_lower_cancellable(
            96,
            &lower,
            &b,
            SolverKind::SkylineLdlt,
            CancelToken::never(),
        )
        .unwrap();
        assert_eq!(open.len(), 96);
        // Entry check plus the i=0 factor check succeed; the i=32 check trips.
        let token = CancelToken::cancel_after_checks(2);
        let err =
            solve_lower_cancellable(96, &lower, &b, SolverKind::SkylineLdlt, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }

    #[test]
    fn pcg_cancels_during_iteration() {
        let (lower, b) = wide_system(48);
        for kind in [SolverKind::PcgJacobi, SolverKind::PcgSsor] {
            let open = solve_lower_cancellable(48, &lower, &b, kind, CancelToken::never()).unwrap();
            assert_eq!(open.len(), 48);
            // Entry check succeeds; the first PCG iteration check trips.
            let token = CancelToken::cancel_after_checks(1);
            let err = solve_lower_cancellable(48, &lower, &b, kind, &token).unwrap_err();
            assert!(err.canceled, "{kind:?} {}", err.message);
        }
    }

    #[test]
    fn skyline_cancels_from_another_thread() {
        let (lower, b) = wide_system(256);
        let token = CancelToken::new();
        let worker_token = token.clone();
        let worker = std::thread::spawn(move || {
            solve_lower_cancellable(256, &lower, &b, SolverKind::SkylineLdlt, &worker_token)
        });
        token.cancel();
        match worker.join().expect("skyline worker panicked") {
            Ok(_) => {
                let again = CancelToken::new();
                again.cancel();
                let (lower, b) = wide_system(16);
                let err = solve_lower_cancellable(16, &lower, &b, SolverKind::SkylineLdlt, &again)
                    .unwrap_err();
                assert!(err.canceled);
            }
            Err(err) => assert!(err.canceled, "{}", err.message),
        }
    }
}
