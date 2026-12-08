//! Small dense QR experiments; no dependencies. Q uses column storage.
type Matrix = Vec<Vec<f64>>;
#[derive(Debug, Clone, Copy)]
enum Method { Classical, Modified, Householder }

fn dot(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    x.iter().zip(y).map(|(a,b)| a*b).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0.0_f64, |a,&b| a.hypot(b))
}

fn qr(a: &[Vec<f64>], method: Method) -> Result<(Matrix, Matrix), &'static str> {
    let m = a.len();
    let n = a.first().map_or(0, Vec::len);
    if n == 0 || n > m || a.iter().any(|row| row.len() != n) {
        return Err("expected a tall rectangular matrix");
    }
    let mut cols: Matrix = (0..n).map(|j| a.iter().map(|row| row[j]).collect()).collect();
    let guard = 8.0 * f64::EPSILON * cols.iter().map(|c| norm(c)).fold(0.0, f64::max);
    let mut r = vec![vec![0.0; n]; n];
    let mut q: Matrix = Vec::new();
    if !matches!(method, Method::Householder) {
        for (j, c) in cols.iter().enumerate() {
            let mut v = c.clone();
            for (i, qi) in q.iter().enumerate() {
                let t = dot(qi, if matches!(method, Method::Classical) {c} else {&v});
                r[i][j] = t;
                for (x, y) in v.iter_mut().zip(qi) { *x -= t*y; }
            }
            let scale = norm(&v);
            if scale <= guard { return Err("numerically dependent columns"); }
            r[j][j] = scale;
            q.push(v.iter().map(|x| x/scale).collect());
        }
        return Ok((q,r));
    }

    let mut reflectors: Matrix = Vec::new();
    for j in 0..n {
        let mut v = cols[j][j..].to_vec();
        let scale = norm(&v);
        if scale <= guard { return Err("numerically dependent columns"); }
        for x in &mut v { *x /= scale; }
        v[0] += if v[0] >= 0.0 {1.0} else {-1.0};
        let scale = norm(&v);
        for x in &mut v { *x /= scale; }
        for (k, col) in cols.iter_mut().enumerate().skip(j) {
            apply(&v, &mut col[j..]);
            r[j][k] = col[j];
        }
        reflectors.push(v);
    }
    for j in 0..n {
        let mut c = vec![0.0; m];
        c[j] = 1.0;
        for (k, v) in reflectors.iter().enumerate().rev() {
            apply(v, &mut c[k..]);
        }
        q.push(c);
    }
    Ok((q,r))
}

fn apply(v: &[f64], x: &mut [f64]) {
    let h = 2.0 * dot(v,x);
    for (x,z) in x.iter_mut().zip(v) { *x -= h*z; }
}

fn measure(a: &[Vec<f64>], q: &[Vec<f64>], r: &[Vec<f64>]) -> (f64, f64) {
    let (mut error, mut scale, mut orth) = (0.0,0.0,0.0);
    for (i,row) in a.iter().enumerate() {
        for (j,x) in row.iter().enumerate() {
            let y: f64 = q.iter().zip(r).map(|(c, rr)| c[i]*rr[j]).sum();
            error += (x-y).powi(2);
            scale += x*x;
        }
    }
    for (i,x) in q.iter().enumerate() {
        for (j,y) in q.iter().enumerate() {
            orth += (dot(x,y) - f64::from(i==j)).powi(2);
        }
    }
    ((error/scale).sqrt(),orth.sqrt())
}

fn main() {
    let methods = [Method::Classical, Method::Modified, Method::Householder];
    for seed in 0..1024 {
        let a: Matrix = (0..5).map(|i| (0..3).map(|j|
            16.0*f64::from(i==j) +
            f64::from(((i+j+2)*(seed+5)+(i*j+1)*(seed/7+3))%17-8)/8.0
        ).collect()).collect();
        for method in methods {
            let (q,r) = qr(&a,method).unwrap();
            let (rec,orth) = measure(&a,&q,&r);
            assert!(rec < 3e-15 && orth < 3e-15, "{seed} {method:?}: {rec}, {orth}");
        }
    }
    let duplicate = [vec![1.0,1.0], vec![0.0,0.0], vec![0.0,0.0]];
    let eps = 1e-8;
    let stress = [vec![1.0;3], vec![eps,0.0,0.0], vec![0.0,eps,0.0], vec![0.0,0.0,eps]];
    for method in methods {
        assert!(qr(&duplicate,method).is_err());
        let (q,r) = qr(&stress,method).unwrap();
        let (rec,orth) = measure(&stress,&q,&r);
        assert!(rec < 3e-15);
        assert!(match method {
            Method::Classical => orth > 0.3,
            Method::Modified => orth < 1e-6,
            Method::Householder => orth < 3e-15,
        });
        println!("{method:12?} relative residual={rec:.3e} orthogonality={orth:.3e}");
    }
    println!("3072 well-conditioned factorizations, 3 rank guards and 3 stress cases passed");
}
