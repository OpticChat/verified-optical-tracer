//! Thin-layer benchmark: fixed-epsilon baseline (three epsilon values) vs the FP64 kernel.
//!
//! Baseline (fair version): standard Woop watertight intersection, origin advanced by a fixed
//! `eps` along the new ray direction, IOR tracked as a state variable, and optical path
//! length measured between the true hit points (so for layers thicker than `eps` it is exact).
//! The only thing that differs from the kernel is the fixed `eps`.
//!
//! Geometry: an axis-aligned slab (n = 1.52), thickness 10 mm → 10 nm (100 log-spaced
//! points), 200 stratified rays per point (0°..70° incidence, golden-angle azimuth).
//! Rotated / translated slabs are covered by the property tests, not by this chart.
//!
//! Outputs:
//! - `../artifacts/benchmark_results.csv`
//! - `../artifacts/comparison_chart.svg`

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use verified_optical_tracer::math::Vec3;
use verified_optical_tracer::medium::{Medium, MediumStack};
use verified_optical_tracer::tracer::{trace_ray, OpticalScene};
use verified_optical_tracer::watertight::WatertightRay;

const EPSILONS: [f64; 3] = [1e-4, 1e-6, 1e-8];
const NUM_POINTS: usize = 100;
const RAYS_PER_POINT: usize = 200;
const SLAB_IOR: f64 = 1.52;

/// Baseline: fixed `eps` along the ray, IOR state, OPL between true hit points.
fn trace_baseline(scene: &OpticalScene, origin: Vec3, dir: Vec3, slab_ior: f64, eps: f64) -> (usize, f64) {
    let mut pos = origin;
    let mut d = dir.normalize();
    let mut current_ior = 1.0;
    let mut hits = 0usize;
    let mut internal_opl = 0.0;
    let mut last_hit: Option<Vec3> = None;

    for _ in 0..16 {
        let Some(hit) = WatertightRay::new(pos, d).intersect_mesh(&scene.triangles, None) else {
            break;
        };
        if let Some(prev) = last_hit {
            internal_opl += (hit.point - prev).norm() * current_ior;
        }
        hits += 1;
        last_hit = Some(hit.point);

        let cos_raw = d.dot(hit.normal);
        let entering = cos_raw < 0.0;
        let (n_inc, cos_i, n2) = if entering {
            (hit.normal, -cos_raw, slab_ior)
        } else {
            (-hit.normal, cos_raw, 1.0)
        };
        let eta = current_ior / n2;
        let sin2_t = eta * eta * (1.0 - cos_i * cos_i).max(0.0);
        if sin2_t > 1.0 {
            d = (d + (2.0 * cos_i) * n_inc).normalize();
        } else {
            let cos_t = (1.0 - sin2_t).max(0.0).sqrt();
            d = (eta * d + (eta * cos_i - cos_t) * n_inc).normalize();
            current_ior = n2;
        }
        pos = hit.point + d * eps;
    }
    (hits, internal_opl)
}

struct SamplePoint {
    thickness_m: f64,
    base_loss_pct: [f64; 3],
    base_opl_err: [f64; 3],
    verified_loss_pct: f64,
    verified_opl_err: f64,
}

fn run_benchmark() -> Vec<SamplePoint> {
    let mut results = Vec::with_capacity(NUM_POINTS);
    for i in 0..NUM_POINTS {
        let frac = i as f64 / (NUM_POINTS - 1) as f64;
        let d = 10.0f64.powf(-2.0 - 6.0 * frac);

        let half_w = 50.0;
        let mut scene = OpticalScene::new();
        scene.add_box(
            Medium::new(1, 10, SLAB_IOR),
            Vec3::new(-half_w, -half_w, 0.0),
            Vec3::new(half_w, half_w, d),
        );

        let mut base_lost = [0usize; 3];
        let mut base_err = [0.0f64; 3];
        let mut ver_lost = 0usize;
        let mut ver_err = 0.0;

        for r in 0..RAYS_PER_POINT {
            let u = (r as f64 + 0.5) / RAYS_PER_POINT as f64;
            let theta = (70.0 * u).to_radians();
            let phi = 2.399_963_229_728_653 * r as f64; // golden angle
            let dir = Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos()).normalize();
            let origin = -dir * 1.0;

            let sin_refr = theta.sin() / SLAB_IOR;
            let cos_refr = (1.0 - sin_refr * sin_refr).sqrt();
            let analytic = SLAB_IOR * d / cos_refr;

            for (k, &eps) in EPSILONS.iter().enumerate() {
                let (hits, opl) = trace_baseline(&scene, origin, dir, SLAB_IOR, eps);
                if hits != 2 {
                    base_lost[k] += 1;
                    base_err[k] += 1.0; // lost ray counted as 100% OPL error
                } else {
                    base_err[k] += ((opl - analytic).abs() / analytic).min(1.0);
                }
            }

            let ver = trace_ray(&scene, origin, dir, MediumStack::new(), 16);
            if ver.steps.len() != 2 || !ver.final_stack.is_empty() {
                ver_lost += 1;
                ver_err += 1.0;
            } else {
                ver_err += (ver.internal_opl - analytic).abs() / analytic;
            }
        }

        let n = RAYS_PER_POINT as f64;
        results.push(SamplePoint {
            thickness_m: d,
            base_loss_pct: base_lost.map(|l| 100.0 * l as f64 / n),
            base_opl_err: base_err.map(|e| e / n),
            verified_loss_pct: 100.0 * ver_lost as f64 / n,
            verified_opl_err: ver_err / n,
        });
    }
    results
}

fn write_csv(path: &PathBuf, data: &[SamplePoint]) {
    let mut f = File::create(path).expect("failed to create benchmark_results.csv");
    writeln!(
        f,
        "thickness_m,baseline_eps1e-4_loss_pct,baseline_eps1e-6_loss_pct,baseline_eps1e-8_loss_pct,baseline_eps1e-4_opl_rel_err,baseline_eps1e-6_opl_rel_err,baseline_eps1e-8_opl_rel_err,verified_loss_pct,verified_opl_rel_err"
    )
    .unwrap();
    for p in data {
        writeln!(
            f,
            "{:.6e},{:.4},{:.4},{:.4},{:.6e},{:.6e},{:.6e},{:.4},{:.6e}",
            p.thickness_m,
            p.base_loss_pct[0],
            p.base_loss_pct[1],
            p.base_loss_pct[2],
            p.base_opl_err[0],
            p.base_opl_err[1],
            p.base_opl_err[2],
            p.verified_loss_pct,
            p.verified_opl_err
        )
        .unwrap();
    }
}

fn write_svg(path: &PathBuf, data: &[SamplePoint]) {
    let width = 1280.0f64;
    let height = 580.0f64;
    let (p1_x, p1_w, p2_x, p2_w) = (88.0, 510.0, 710.0, 510.0);
    let (py, ph) = (115.0, 325.0);

    let map_x = |d: f64, px: f64, pw: f64| -> f64 {
        let t = (-2.0 - d.log10()) / 6.0;
        px + t.clamp(0.0, 1.0) * pw
    };
    let map_y_loss = |pct: f64| -> f64 { py + ph - (pct.clamp(0.0, 100.0) / 100.0) * ph };
    let map_y_err = |err: f64| -> f64 {
        let t = (err.clamp(1e-17, 1.0).log10() + 17.0) / 17.0;
        py + ph - t.clamp(0.0, 1.0) * ph
    };

    let base_cols = ["#ef4444", "#f97316", "#facc15"];
    let max_ver_loss = data.iter().map(|p| p.verified_loss_pct).fold(0.0f64, f64::max);
    let max_ver_err = data.iter().map(|p| p.verified_opl_err).fold(0.0f64, f64::max);

    let mut svg = String::new();
    svg.push_str(&format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">
  <defs>
    <linearGradient id="bgGrad" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#0b1120"/>
      <stop offset="100%" stop-color="#0f172a"/>
    </linearGradient>
  </defs>
  <rect width="{width}" height="{height}" fill="url(#bgGrad)" rx="14"/>
  <text x="48" y="48" fill="#f8fafc" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="23" font-weight="700">Thin dielectric layers: fixed-ε baseline (3 values) vs scale-adaptive FP64 kernel</text>
  <text x="1232" y="48" text-anchor="end" fill="#64748b" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12">minimal worked example</text>
  <text x="48" y="74" fill="#94a3b8" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="13.5">Axis-aligned slab, n = 1.52, 10 mm → 10 nm (100 points × 200 rays). Baseline = same intersector, OPL between true hits; only the fixed ε differs.</text>
  <rect x="{p1_x}" y="{py}" width="{p1_w}" height="{ph}" fill="#111827" stroke="#1e293b" stroke-width="1.5" rx="6"/>
  <text x="{p1_x}" y="102" fill="#e2e8f0" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="14.5" font-weight="600">A. Lost rays (exit interface skipped), %</text>
  <rect x="{p2_x}" y="{py}" width="{p2_w}" height="{ph}" fill="#111827" stroke="#1e293b" stroke-width="1.5" rx="6"/>
  <text x="{p2_x}" y="102" fill="#e2e8f0" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="14.5" font-weight="600">B. Mean OPL relative error (lost ray = 1.0), log scale</text>
"##
    ));

    for pct in [0, 25, 50, 75, 100] {
        let y = map_y_loss(pct as f64);
        svg.push_str(&format!(
            "  <line x1=\"{p1_x}\" y1=\"{y:.2}\" x2=\"{xe:.2}\" y2=\"{y:.2}\" stroke=\"#1e293b\" stroke-dasharray=\"4,4\"/>\n  <text x=\"{tx:.2}\" y=\"{ty:.2}\" text-anchor=\"end\" fill=\"#94a3b8\" font-family=\"Consolas, monospace\" font-size=\"11.5\">{pct}%</text>\n",
            xe = p1_x + p1_w, tx = p1_x - 10.0, ty = y + 4.0
        ));
    }
    for exp in [-16, -12, -8, -4, 0] {
        let y = map_y_err(10.0f64.powi(exp));
        svg.push_str(&format!(
            "  <line x1=\"{p2_x}\" y1=\"{y:.2}\" x2=\"{xe:.2}\" y2=\"{y:.2}\" stroke=\"#1e293b\" stroke-dasharray=\"4,4\"/>\n  <text x=\"{tx:.2}\" y=\"{ty:.2}\" text-anchor=\"end\" fill=\"#94a3b8\" font-family=\"Consolas, monospace\" font-size=\"11.5\">1e{exp}</text>\n",
            xe = p2_x + p2_w, tx = p2_x - 10.0, ty = y + 4.0
        ));
    }
    for (d, label) in [(1e-2, "10 mm"), (1e-3, "1 mm"), (1e-4, "100 µm"), (1e-5, "10 µm"), (1e-6, "1 µm"), (1e-7, "100 nm"), (1e-8, "10 nm")] {
        for &(px, pw) in &[(p1_x, p1_w), (p2_x, p2_w)] {
            let x = map_x(d, px, pw);
            svg.push_str(&format!(
                "  <line x1=\"{x:.2}\" y1=\"{py}\" x2=\"{x:.2}\" y2=\"{yb:.2}\" stroke=\"#1e293b\" stroke-dasharray=\"4,4\"/>\n  <text x=\"{x:.2}\" y=\"{ty:.2}\" text-anchor=\"middle\" fill=\"#94a3b8\" font-family=\"Consolas, monospace\" font-size=\"11\">{label}</text>\n",
                yb = py + ph, ty = py + ph + 20.0
            ));
        }
    }

    for (k, eps) in EPSILONS.iter().enumerate() {
        let mut loss = String::new();
        let mut err = String::new();
        for p in data {
            loss.push_str(&format!("{:.2},{:.2} ", map_x(p.thickness_m, p1_x, p1_w), map_y_loss(p.base_loss_pct[k])));
            err.push_str(&format!("{:.2},{:.2} ", map_x(p.thickness_m, p2_x, p2_w), map_y_err(p.base_opl_err[k])));
        }
        let col = base_cols[k];
        svg.push_str(&format!(
            "  <polyline fill=\"none\" stroke=\"{col}\" stroke-width=\"2.8\" stroke-linejoin=\"round\" points=\"{loss}\"/>\n  <polyline fill=\"none\" stroke=\"{col}\" stroke-width=\"2.8\" stroke-linejoin=\"round\" points=\"{err}\"/>\n"
        ));
        // annotate the cliff location
        let x = map_x(*eps, p1_x, p1_w);
        if *eps >= 1e-8 && *eps <= 1e-2 {
            svg.push_str(&format!(
                "  <text x=\"{tx:.2}\" y=\"{ty:.2}\" fill=\"{col}\" font-family=\"Inter, Segoe UI, Arial, sans-serif\" font-size=\"11\" font-weight=\"600\">ε={eps:e}</text>\n",
                tx = (x - 52.0).max(p1_x + 4.0),
                ty = py + 18.0 + 15.0 * k as f64
            ));
        }
    }
    let mut vloss = String::new();
    let mut verr = String::new();
    for p in data {
        vloss.push_str(&format!("{:.2},{:.2} ", map_x(p.thickness_m, p1_x, p1_w), map_y_loss(p.verified_loss_pct)));
        verr.push_str(&format!("{:.2},{:.2} ", map_x(p.thickness_m, p2_x, p2_w), map_y_err(p.verified_opl_err)));
    }
    svg.push_str(&format!(
        "  <polyline fill=\"none\" stroke=\"#10b981\" stroke-width=\"3.2\" stroke-linejoin=\"round\" points=\"{vloss}\"/>\n  <polyline fill=\"none\" stroke=\"#10b981\" stroke-width=\"3.2\" stroke-linejoin=\"round\" stroke-dasharray=\"7,4\" points=\"{verr}\"/>\n"
    ));

    svg.push_str(&format!(
        r##"  <text x="{ax1:.2}" y="482" text-anchor="middle" fill="#cbd5e1" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5">Layer thickness (log scale)</text>
  <text x="{ax2:.2}" y="482" text-anchor="middle" fill="#cbd5e1" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5">Layer thickness (log scale)</text>
  <rect x="48" y="500" width="1184" height="62" fill="#111827" stroke="#1e293b" stroke-width="1" rx="8"/>
  <line x1="66" y1="520" x2="96" y2="520" stroke="#ef4444" stroke-width="3.5"/><text x="104" y="524" fill="#fca5a5" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5">Baseline ε = 1e-4 m</text>
  <line x1="256" y1="520" x2="286" y2="520" stroke="#f97316" stroke-width="3.5"/><text x="294" y="524" fill="#fdba74" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5">Baseline ε = 1e-6 m</text>
  <line x1="446" y1="520" x2="476" y2="520" stroke="#facc15" stroke-width="3.5"/><text x="484" y="524" fill="#fde68a" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5">Baseline ε = 1e-8 m</text>
  <line x1="636" y1="520" x2="666" y2="520" stroke="#10b981" stroke-width="3.5"/><text x="674" y="524" fill="#6ee7b7" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12.5" font-weight="600">FP64 ULP-offset kernel: max loss {mvl:.2}%, max mean OPL error {mve:.1e}</text>
  <text x="66" y="548" fill="#94a3b8" font-family="Inter, Segoe UI, Arial, sans-serif" font-size="12">Loss cliff ≈ where layer thickness ≈ ε. Baseline OPL uses hit points (~1e-16 m absolute rounding), so its relative error grows as layers thin; the kernel measures plane distance from the exact previous hit.</text>
</svg>
"##,
        ax1 = p1_x + p1_w * 0.5,
        ax2 = p2_x + p2_w * 0.5,
        mvl = max_ver_loss,
        mve = max_ver_err,
    ));

    let mut f = File::create(path).expect("failed to create comparison_chart.svg");
    f.write_all(svg.as_bytes()).unwrap();
}

fn main() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let artifacts_dir = manifest_dir
        .parent()
        .expect("rust/ should be inside repository root")
        .join("artifacts");
    fs::create_dir_all(&artifacts_dir).expect("failed to create artifacts directory");
    let csv_path = artifacts_dir.join("benchmark_results.csv");
    let svg_path = artifacts_dir.join("comparison_chart.svg");

    let data = run_benchmark();
    write_csv(&csv_path, &data);
    write_svg(&svg_path, &data);

    println!("=== Thin-layer benchmark ===");
    println!("CSV written to : {}", csv_path.display());
    println!("SVG written to : {}", svg_path.display());
    for (k, eps) in EPSILONS.iter().enumerate() {
        let first_loss = data.iter().find(|p| p.base_loss_pct[k] > 0.0).map(|p| p.thickness_m);
        let max_err_clean = data
            .iter()
            .filter(|p| p.base_loss_pct[k] == 0.0)
            .map(|p| p.base_opl_err[k])
            .fold(0.0f64, f64::max);
        println!(
            "Baseline eps={:e}: first loss at d={:?}, max mean OPL err where no loss = {:.3e}, loss at 10 nm = {:.1}%",
            eps,
            first_loss,
            max_err_clean,
            data.last().unwrap().base_loss_pct[k]
        );
    }
    println!(
        "Verified kernel : max loss = {:.2}%, max mean OPL rel err = {:.3e}",
        data.iter().map(|p| p.verified_loss_pct).fold(0.0f64, f64::max),
        data.iter().map(|p| p.verified_opl_err).fold(0.0f64, f64::max)
    );
}
