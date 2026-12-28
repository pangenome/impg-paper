// Classical multidimensional scaling with the eigensolver of impg (nalgebra SymmetricEigen), in 32 and 64 bit. "returned": the eigenvalue that
// the solver gives to each eigenvector v. "vBv": the eigenvalue of v computed from the matrix. stdin: region, n, n x n distances; stdout: region, mode, axis, n coordinates.
use nalgebra::{convert, DMatrix, RealField, SymmetricEigen};
use std::io::{self, BufRead, Write};
fn axes<T: RealField + Copy>(d: &DMatrix<f64>, vbv: bool) -> Vec<Vec<T>> {
    let n = d.nrows();
    let d: DMatrix<T> = d.map(|x| { let y: T = convert(x); y * y });
    let c = DMatrix::<T>::identity(n, n) - DMatrix::from_element(n, n, convert(1.0 / n as f64));
    let b = &c * d * &c * convert::<f64, T>(-0.5);
    let e = SymmetricEigen::new(b.clone());
    let mut p: Vec<(T, usize)> = (0..n).map(|i| (if vbv { e.eigenvectors.column(i).dot(&(&b * e.eigenvectors.column(i))) } else { e.eigenvalues[i] }, i)).collect();
    p.sort_by(|x, y| y.0.partial_cmp(&x.0).expect("eigenvalue is not a number"));
    p.iter().filter(|x| x.0 > convert(1e-10)).take(10.min(n - 1)).map(|&(l, i)| e.eigenvectors.column(i).iter().map(|&x| x * l.sqrt()).collect()).collect()
}
fn main() -> io::Result<()> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let n: usize = f[1].parse().expect("n");
        let d = DMatrix::from_row_iterator(n, n, f[2].split(' ').map(|x| x.parse::<f64>().expect("distance")));
        let mut show = |m: &str, a: Vec<Vec<f64>>| -> io::Result<()> {
            for (i, v) in a.iter().enumerate() { writeln!(out, "{}\t{m}\t{}\t{}", f[0], i + 1, v.iter().map(|x| format!("{x:.9}")).collect::<Vec<_>>().join(" "))?; }
            Ok(())
        };
        let up = |a: Vec<Vec<f32>>| a.into_iter().map(|v| v.into_iter().map(f64::from).collect()).collect::<Vec<Vec<f64>>>();
        show("f32_returned", up(axes::<f32>(&d, false)))?; show("f32_vBv", up(axes::<f32>(&d, true)))?;
        show("f64_returned", axes::<f64>(&d, false))?; show("f64_vBv", axes::<f64>(&d, true))?;
    }
    Ok(())
}
