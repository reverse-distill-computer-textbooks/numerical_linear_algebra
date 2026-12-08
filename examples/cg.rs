//! Matrix-free CG and Jacobi PCG on a scaled 1D Laplacian.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x,y)| x*y).sum()
}
fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(u,v)| u-v).collect()
}

fn solve<F: Fn(&[f64]) -> Vec<f64>>(
    apply: &F, b: &[f64], diag: &[f64],
) -> Result<(Vec<f64>, usize), &'static str> {
    if b.len()!=diag.len() || diag.iter().any(|d| !d.is_finite() || *d <= 0.0) {
        return Err("expected a positive preconditioner diagonal");
    }
    let target2 = 1e-20 * dot(b,b);
    let (mut x, mut r) = (vec![0.0; b.len()], b.to_vec());
    if dot(&r,&r) <= target2 { return Ok((x,0)); }
    let pre = |r: &[f64]| -> Vec<f64> {r.iter().zip(diag).map(|(v,d)| v/d).collect()};
    let mut p = pre(&r);
    let mut rz = dot(&r, &p);
    for k in 1..=3000 {
        let ap = apply(&p);
        let curvature = dot(&p,&ap);
        if !curvature.is_finite() || curvature <= 0.0 { return Err("nonpositive curvature"); }
        let alpha = rz/curvature;
        for i in 0..b.len() {
            x[i] += alpha*p[i];
            r[i] -= alpha*ap[i];
        }
        if dot(&r,&r) <= target2 {
            let true_r = difference(b, &apply(&x));
            if dot(&true_r,&true_r) <= target2 { return Ok((x,k)); }
            r = true_r;
            p = pre(&r);
            rz = dot(&r,&p);
            continue;
        }
        let z = pre(&r);
        let new_rz = dot(&r,&z);
        let beta = new_rz/rz;
        for (u,v) in p.iter_mut().zip(z) { *u = v + beta * *u; }
        rz = new_rz;
    }
    Err("CG iteration limit")
}

fn main() {
    let mut totals = [0,0];
    for n in [8,16,32] {
        for seed in 0..8 {
            let s: Vec<_> = (0..n).map(|i| 10.0_f64.powf(f64::from((3*i+seed)%5)/2.0)).collect();
            let apply = |x: &[f64]| {
                let mut v = vec![0.0];
                v.extend(s.iter().zip(x).map(|(d,y)| d*y));
                v.push(0.0);
                s.iter().enumerate().map(|(i,d)| d*(2.0*v[i+1]-v[i]-v[i+2])).collect()
            };
            let exact: Vec<_> = (0..n).map(|i| f64::from((7*i+3*seed)%11-5)).collect();
            let b = apply(&exact);
            let jacobi: Vec<_> = s.iter().map(|d| 2.0*d*d).collect();
            for (j,d) in [vec![1.0; n as usize], jacobi].iter().enumerate() {
                let (x,k) = solve(&apply,&b,d).unwrap();
                let r = difference(&b,&apply(&x));
                assert!((dot(&r,&r)/dot(&b,&b)).sqrt() <= 1e-10);
                assert!(difference(&x,&exact).iter().all(|v| v.abs()<3e-5));
                if j==1 { assert!(k <= n as usize + 1); }
                totals[j] += k;
            }
        }
    }
    assert!(totals[0] > totals[1]);
    assert_eq!(solve(&|x| x.to_vec(), &[0.0], &[1.0]), Ok((vec![0.0],0)));
    assert!(solve(&|x| x.iter().map(|u| -u).collect(), &[1.0], &[1.0]).is_err());
    println!("48 solves and 2 edge cases passed; total iterations: CG={}, Jacobi PCG={}", totals[0], totals[1]);
}
