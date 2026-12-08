//! Large-font 3-row case study (ZH & EN), 1200 x 960, generated from real traces.
//!
//! Same geometry and tracers as `generate_splice_visual` (see `common/splice.rs`):
//! rows are chosen AUTOMATICALLY — for each row we scan rays from a fixed source and take the
//! ray closest to a reference angle that satisfies the row's condition (printed to stdout and
//! shown in the figure). All labels are computed from the traced data.
//!
//! Outputs:
//! - `../artifacts/three_failure_cases_zh.svg`
//! - `../artifacts/three_failure_cases_en.svg`

#[path = "common/splice.rs"]
mod splice;

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use splice::*;
use verified_optical_tracer::math::Vec3;

const EPS: f64 = 1e-4;

#[derive(Copy, Clone, PartialEq, Eq)]
enum Lang {
    Zh,
    En,
}

#[derive(Copy, Clone, PartialEq, Eq)]
enum RowKind {
    Clean,
    PunchOut,
    MissedTir,
}

struct Case {
    kind: RowKind,
    deg: f64,
    verified: VerifiedTrace,
    baseline: BaselineTrace,
}

/// Scan rays from `src` (0.01° steps in [-42°, 42°]) and return the one closest to `ref_deg`
/// satisfying `cond`.
fn pick(
    scene: &verified_optical_tracer::tracer::OpticalScene,
    faces: &[ConformalFace],
    src: Vec3,
    ref_deg: f64,
    kind: RowKind,
) -> Case {
    let mut cands: Vec<f64> = (0..=8400).map(|i| -42.0 + 0.01 * i as f64).collect();
    cands.sort_by(|a, b| (a - ref_deg).abs().partial_cmp(&(b - ref_deg).abs()).unwrap());
    for deg in cands {
        let d = ray_dir_deg(deg);
        let b = trace_baseline(faces, src, d, EPS);
        let v = trace_verified(scene, src, d);
        let passes_t = v.nodes.iter().any(|n| (n.n_out - N_T).abs() < 1e-12);
        let ok = match kind {
            RowKind::Clean => !b.skipped() && passes_t,
            RowKind::PunchOut => b.punch_out() && !b.missed_tir(),
            RowKind::MissedTir => b.missed_tir(),
        };
        if ok {
            return Case { kind, deg, verified: v, baseline: b };
        }
    }
    panic!("no ray satisfies the requested condition");
}

fn main() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let artifacts_dir = manifest_dir
        .parent()
        .expect("rust/ should be inside repository root")
        .join("artifacts");
    fs::create_dir_all(&artifacts_dir).expect("failed to create artifacts directory");

    let scene = verified_scene();
    let faces = conformal_faces();

    let cases = vec![
        pick(&scene, &faces, Vec3::new(-0.55e-3, 0.0, 0.0), -3.5, RowKind::Clean),
        pick(&scene, &faces, Vec3::new(-0.55e-3, 0.0, 0.0), -13.5, RowKind::PunchOut),
        pick(&scene, &faces, Vec3::new(-0.35e-3, 0.0, 0.015e-3), -38.0, RowKind::MissedTir),
    ];
    for (i, c) in cases.iter().enumerate() {
        println!(
            "Row {}: angle {:.2} deg, verified nodes {}, baseline nodes {}, failures {:?}",
            i + 1,
            c.deg,
            c.verified.nodes.len(),
            c.baseline.nodes.len(),
            c.baseline.failures.iter().map(|f| &f.kind).collect::<Vec<_>>()
        );
    }

    for (lang, fname) in [
        (Lang::Zh, "three_failure_cases_zh.svg"),
        (Lang::En, "three_failure_cases_en.svg"),
    ] {
        let out_path = artifacts_dir.join(fname);
        write_big_svg(&out_path, lang, &cases);
        println!("Wrote: {}", out_path.display());
    }
}

fn fmt_n(n: f64) -> String {
    format!("{:.2}", n)
}

fn write_big_svg(path: &PathBuf, lang: Lang, cases: &[Case]) {
    let is_zh = lang == Lang::Zh;
    let font_sans = if is_zh {
        "Microsoft YaHei, PingFang SC, Segoe UI, sans-serif"
    } else {
        "Inter, Segoe UI, Arial, sans-serif"
    };
    let font_mono = if is_zh {
        "Consolas, Microsoft YaHei, monospace"
    } else {
        "Consolas, monospace"
    };

    let width = 1200.0f64;
    let height = 960.0f64;
    let panel_x = 32.0;
    let panel_w = 1136.0;
    let panel_h = 240.0;
    let row_ys = [126.0, 412.0, 698.0];

    let x_min = -0.70e-3;
    let x_max = 4.82e-3;
    let scale = panel_w / (x_max - x_min);
    let z_span = panel_h / scale;
    let z_min = -0.5 * z_span;

    let map_x = |wx: f64| -> f64 { panel_x + (wx - x_min) * scale };
    let map_z = |wz: f64, py: f64| -> f64 { py + panel_h - (wz - z_min) * scale };

    let title = if is_zh {
        "三介质共面拼接：验证内核 (○) vs 固定 ε=100µm 基线 (●)"
    } else {
        "3-Medium Cemented Splice: Verified Kernel (○) vs Fixed ε=100µm Baseline (●)"
    };
    let leg_ideal = if is_zh { "验证内核 (介质栈 + FP64 ULP)" } else { "Verified kernel (stack + FP64 ULP)" };
    let leg_actual = if is_zh { "基线 (状态折射率 + 固定 ε)" } else { "Baseline (IOR state + fixed ε)" };

    let mut svg = String::new();
    svg.push_str(&format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">
  <defs>
    <linearGradient id="bg" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#070d19"/>
      <stop offset="100%" stop-color="#0f172a"/>
    </linearGradient>
    <clipPath id="clipR0"><rect x="{panel_x}" y="126" width="{panel_w}" height="{panel_h}" rx="10"/></clipPath>
    <clipPath id="clipR1"><rect x="{panel_x}" y="412" width="{panel_w}" height="{panel_h}" rx="10"/></clipPath>
    <clipPath id="clipR2"><rect x="{panel_x}" y="698" width="{panel_w}" height="{panel_h}" rx="10"/></clipPath>
  </defs>

  <rect width="{width}" height="{height}" fill="url(#bg)" rx="16"/>
  <text x="32" y="48" fill="#f8fafc" font-family="{font_sans}" font-size="27" font-weight="800">{t_esc}</text>

  <line x1="34" y1="78" x2="78" y2="78" stroke="#10b981" stroke-width="4" stroke-dasharray="8,5"/>
  <circle cx="56" cy="78" r="6.5" fill="#070d19" stroke="#10b981" stroke-width="3"/>
  <text x="88" y="84" fill="#6ee7b7" font-family="{font_sans}" font-size="17" font-weight="700">{li_esc}</text>

  <line x1="440" y1="78" x2="484" y2="78" stroke="#ef4444" stroke-width="4"/>
  <circle cx="462" cy="78" r="6" fill="#ef4444" stroke="#ffffff" stroke-width="1.6"/>
  <text x="494" y="84" fill="#fca5a5" font-family="{font_sans}" font-size="17" font-weight="700">{la_esc}</text>
  <text x="1168" y="84" text-anchor="end" fill="#64748b" font-family="{font_sans}" font-size="12">{auto_esc}</text>
"##,
        t_esc = xml_escape(title),
        li_esc = xml_escape(leg_ideal),
        la_esc = xml_escape(leg_actual),
        auto_esc = xml_escape(if is_zh { "最小论证样例 · 光线由程序按条件自动选取" } else { "minimal worked example · rays auto-selected" }),
    ));

    let row_top = |p: f64| -> f64 { row_ys.iter().copied().filter(|&y| y <= p + 1e-9).fold(row_ys[0], f64::max) };
    let draw_tag = |svg: &mut String, px: f64, py: f64, lx: f64, ly: f64, text: &str, stroke: &str, bg: &str, fg: &str| {
        let esc = xml_escape(text);
        let char_units: f64 = text.chars().map(|c| if c.is_ascii() { 8.6 } else { 15.0 }).sum();
        let est_w = char_units + 20.0;
        let lx = lx.clamp(panel_x + est_w * 0.5 + 6.0, panel_x + panel_w - est_w * 0.5 - 6.0);
        let ly = ly.clamp(row_top(py) + 20.0, row_top(py) + panel_h - 18.0);
        let rx = lx - est_w * 0.5;
        let ry = ly - 14.0;
        svg.push_str(&format!(
            r##"    <line x1="{px:.1}" y1="{py:.1}" x2="{lx:.1}" y2="{ly:.1}" stroke="{stroke}" stroke-opacity="0.85" stroke-width="1.8" stroke-dasharray="3,3"/>
    <rect x="{rx:.1}" y="{ry:.1}" width="{est_w:.1}" height="28" fill="{bg}" fill-opacity="0.96" stroke="{stroke}" stroke-width="1.6" rx="6"/>
    <text x="{lx:.1}" y="{ty:.1}" text-anchor="middle" fill="{fg}" font-family="{font_mono}" font-size="14" font-weight="800">{esc}</text>
"##,
            ty = ly + 5.0,
        ));
    };

    for (row_idx, &py) in row_ys.iter().enumerate() {
        let c = &cases[row_idx];
        let clip_id = format!("clipR{row_idx}");
        let (hdr, accent) = match (c.kind, is_zh) {
            (RowKind::Clean, true) => (format!("① 未跳面（{:.2}°）：基线与验证内核逐点重合", c.deg), "#38bdf8"),
            (RowKind::Clean, false) => (format!("① No skipped face ({:.2}°): baseline matches the kernel point-for-point", c.deg), "#38bdf8"),
            (RowKind::PunchOut, true) => (format!("② 尖角（{:.2}°）：ε 一步跳出玻璃，基线仍按玻璃折射率计算", c.deg), "#ef4444"),
            (RowKind::PunchOut, false) => (format!("② Sharp corner ({:.2}°): ε jumps out of the glass, state IOR stays glass", c.deg), "#ef4444"),
            (RowKind::MissedTir, true) => (format!("③ 薄尖端（{:.2}°）：ε 跳过介质3出射面，误持 n=1.25 → 漏判 TIR", c.deg), "#f97316"),
            (RowKind::MissedTir, false) => (format!("③ Thin tip ({:.2}°): ε skips M3's exit face, keeps n=1.25 → TIR missed", c.deg), "#f97316"),
        };

        svg.push_str(&format!(
            r##"  <text x="{tx}" y="{ty}" fill="{accent}" font-family="{font_sans}" font-size="19" font-weight="800">{h_esc}</text>
  <rect x="{panel_x}" y="{py}" width="{panel_w}" height="{panel_h}" fill="#0b1222" stroke="#1e293b" stroke-width="1.8" rx="10"/>
"##,
            tx = panel_x + 4.0,
            ty = py - 10.0,
            h_esc = xml_escape(&hdr),
        ));

        let x0 = map_x(0.0);
        let x1 = map_x(X_END);
        let zt = map_z(HALF_H, py);
        let zb = map_z(-HALF_H, py);
        let ptx = map_x(P_TOP.0);
        let pty = map_z(P_TOP.1, py);
        let pblx = map_x(P_BL.0);
        let pbly = map_z(P_BL.1, py);
        let pbrx = map_x(P_BR.0);
        let pbry = map_z(P_BR.1, py);
        let la = if is_zh { "介质1  n=1.52" } else { "M1  n=1.52" };
        let lb = if is_zh { "介质2  n=1.85" } else { "M2  n=1.85" };
        let lt = if is_zh { "介质3  1.25" } else { "M3  1.25" };

        svg.push_str(&format!(
            r##"  <g clip-path="url(#{clip_id})">
    <polygon points="{x0:.1},{zb:.1} {pblx:.1},{pbly:.1} {ptx:.1},{pty:.1} {x0:.1},{zt:.1}" fill="#0ea5e9" fill-opacity="0.13" stroke="#38bdf8" stroke-width="2.0"/>
    <polygon points="{pbrx:.1},{pbry:.1} {x1:.1},{zb:.1} {x1:.1},{zt:.1} {ptx:.1},{pty:.1}" fill="#6366f1" fill-opacity="0.16" stroke="#818cf8" stroke-width="2.0"/>
    <polygon points="{pblx:.1},{pbly:.1} {pbrx:.1},{pbry:.1} {ptx:.1},{pty:.1}" fill="#f59e0b" fill-opacity="0.22" stroke="#fbbf24" stroke-width="2.4"/>
    <text x="{lax:.1}" y="{lmy:.1}" text-anchor="middle" fill="#7dd3fc" fill-opacity="0.72" font-family="{font_sans}" font-size="16" font-weight="800">{la}</text>
    <text x="{lbx:.1}" y="{lmy:.1}" text-anchor="middle" fill="#a5b4fc" fill-opacity="0.72" font-family="{font_sans}" font-size="16" font-weight="800">{lb}</text>
    <text x="{ptx:.1}" y="{lty:.1}" text-anchor="middle" fill="#fde68a" fill-opacity="0.85" font-family="{font_sans}" font-size="14.5" font-weight="800">{lt}</text>
"##,
            lax = map_x(0.70e-3),
            lbx = map_x(3.40e-3),
            lmy = map_z(0.27e-3, py),
            lty = map_z(-0.30e-3, py),
        ));

        // Paths
        let path_pts = |origin: Vec3, nodes: &[Node], dir: Vec3| -> String {
            let mut s = format!("{:.1},{:.1} ", map_x(origin.x), map_z(origin.z, py));
            for n in nodes {
                s.push_str(&format!("{:.1},{:.1} ", map_x(n.point.x), map_z(n.point.z, py)));
            }
            let last = nodes.last().map_or(origin, |n| n.point);
            let end = last + dir * 1.25e-3;
            s.push_str(&format!("{:.1},{:.1}", map_x(end.x), map_z(end.z, py)));
            s
        };
        let leg_col = if c.kind == RowKind::Clean { "#ef4444" } else { accent };
        svg.push_str(&format!(
            "    <polyline fill=\"none\" stroke=\"{leg_col}\" stroke-width=\"3.8\" stroke-linejoin=\"round\" points=\"{}\"/>\n",
            path_pts(c.baseline.origin, &c.baseline.nodes, c.baseline.final_dir)
        ));
        svg.push_str(&format!(
            "    <polyline fill=\"none\" stroke=\"#10b981\" stroke-width=\"3.5\" stroke-dasharray=\"9,6\" stroke-linejoin=\"round\" points=\"{}\"/>\n",
            path_pts(c.verified.origin, &c.verified.nodes, c.verified.final_dir)
        ));
        for n in &c.baseline.nodes {
            svg.push_str(&format!(
                "    <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"6.0\" fill=\"{leg_col}\" stroke=\"#ffffff\" stroke-width=\"1.6\"/>\n",
                map_x(n.point.x),
                map_z(n.point.z, py)
            ));
        }
        for n in &c.verified.nodes {
            svg.push_str(&format!(
                "    <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"8.2\" fill=\"none\" stroke=\"#10b981\" stroke-width=\"2.8\"/>\n",
                map_x(n.point.x),
                map_z(n.point.z, py)
            ));
        }

        // Data-driven tags
        match c.kind {
            RowKind::Clean => {
                let interesting: Vec<&Node> = c
                    .verified
                    .nodes
                    .iter()
                    .filter(|n| !n.is_tir && ((n.n_in - N_T).abs() < 1e-12 || (n.n_out - N_T).abs() < 1e-12))
                    .collect();
                let offs = [(-120.0, -48.0), (120.0, -48.0)];
                for (k, n) in interesting.iter().take(2).enumerate() {
                    let (hx, hy) = (map_x(n.point.x), map_z(n.point.z, py));
                    draw_tag(&mut svg, hx, hy, hx + offs[k].0, hy + offs[k].1, &format!("{}→{}", fmt_n(n.n_in), fmt_n(n.n_out)), "#38bdf8", "#0c2233", "#bae6fd");
                }
                if let Some(n) = c.verified.nodes.last() {
                    let dev = path_deviation(&c.baseline.nodes, &c.verified.nodes).unwrap_or(f64::NAN);
                    let (hx, hy) = (map_x(n.point.x), map_z(n.point.z, py));
                    let t = if is_zh { format!("偏差 {:.0e} m", dev) } else { format!("Δ = {:.0e} m", dev) };
                    draw_tag(&mut svg, hx, hy, hx + 70.0, hy + 46.0, &t, "#10b981", "#022c22", "#a7f3d0");
                }
            }
            RowKind::PunchOut | RowKind::MissedTir => {
                // Verified kernel: label TIR events and the first refraction into/out of M3.
                let mut used = 0;
                let voffs = if c.kind == RowKind::MissedTir {
                    [(190.0, 30.0), (-230.0, -40.0)]
                } else {
                    [(-150.0, -58.0), (200.0, -40.0)]
                };
                // Prefer the decisive nodes: TIR inside M2 (n=1.85), then refraction out of M3,
                // then any other TIR.
                let mut ordered: Vec<&Node> = Vec::new();
                ordered.extend(c.verified.nodes.iter().filter(|n| n.is_tir && (n.n_in - N_B).abs() < 1e-12).take(1));
                ordered.extend(c.verified.nodes.iter().filter(|n| !n.is_tir && (n.n_in - N_T).abs() < 1e-12).take(1));
                ordered.extend(c.verified.nodes.iter().filter(|n| n.is_tir && (n.n_in - N_B).abs() >= 1e-12));
                for n in ordered {
                    if used >= 2 {
                        break;
                    }
                    let label = if n.is_tir {
                        Some(if is_zh { format!("内核 TIR (n={})", fmt_n(n.n_in)) } else { format!("Kernel TIR (n={})", fmt_n(n.n_in)) })
                    } else if (n.n_in - N_T).abs() < 1e-12 && (n.n_out - 1.0).abs() > 1e-12 {
                        Some(if is_zh { format!("内核 {}→{}", fmt_n(n.n_in), fmt_n(n.n_out)) } else { format!("Kernel {}→{}", fmt_n(n.n_in), fmt_n(n.n_out)) })
                    } else {
                        None
                    };
                    if let Some(t) = label {
                        let (hx, hy) = (map_x(n.point.x), map_z(n.point.z, py));
                        draw_tag(&mut svg, hx, hy, hx + voffs[used].0, hy + voffs[used].1, &t, "#10b981", "#022c22", "#a7f3d0");
                        used += 1;
                    }
                }
                // Baseline: label the decisive failure.
                let target = if c.kind == RowKind::MissedTir {
                    c.baseline.failures.iter().find(|f| matches!(f.kind, FailureKind::MissedTir { .. }))
                } else {
                    c.baseline.failures.iter().find(|f| matches!(f.kind, FailureKind::PunchOut { .. }))
                };
                if let Some(f) = target {
                    let (hx, hy) = (map_x(f.point.x), map_z(f.point.z, py));
                    let t = match f.kind {
                        FailureKind::MissedTir { inc_deg, state_n, true_n } => {
                            let crit = (1.0f64 / state_n).asin().to_degrees();
                            if is_zh {
                                format!("误持 n={} ({:.1}°<{:.1}°) 漏判 TIR；实际 n={}", fmt_n(state_n), inc_deg, crit, fmt_n(true_n))
                            } else {
                                format!("Wrong n={} ({:.1}°<{:.1}°) → no TIR; true n={}", fmt_n(state_n), inc_deg, crit, fmt_n(true_n))
                            }
                        }
                        FailureKind::PunchOut { state_n } => {
                            if is_zh {
                                format!("ε 跳出玻璃，仍按 n={} 计算", fmt_n(state_n))
                            } else {
                                format!("ε exits glass, still uses n={}", fmt_n(state_n))
                            }
                        }
                        _ => String::new(),
                    };
                    let (ox, oy) = if c.kind == RowKind::MissedTir { (40.0, 72.0) } else { (-150.0, 70.0) };
                    draw_tag(&mut svg, hx, hy, hx + ox, (hy + oy).min(py + panel_h - 18.0), &t, accent, "#431407", "#fed7aa");
                }
            }
        }

        svg.push_str(&format!(
            "    <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"6.5\" fill=\"#fef08a\" stroke=\"#f59e0b\" stroke-width=\"2.2\"/>\n  </g>\n",
            map_x(c.verified.origin.x),
            map_z(c.verified.origin.z, py)
        ));
    }

    svg.push_str("</svg>\n");
    let mut f = File::create(path).expect("failed to write three_failure_cases svg");
    f.write_all(svg.as_bytes()).unwrap();
}
