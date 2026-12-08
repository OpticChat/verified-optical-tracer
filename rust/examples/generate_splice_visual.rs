//! Panoramic 41-ray comparison on the 3-medium spliced assembly (EN & ZH).
//!
//! Both tracers see the SAME geometry (see `common/splice.rs`):
//! - Baseline: conformal two-sided mesh + IOR state variable + fixed `eps = 100 µm` along the
//!   ray. Generic code, no scene-specific branches; failures are detected only from the faces
//!   the eps jump steps over.
//! - Verified kernel: three closed meshes with exactly shared faces, priority `MediumStack`,
//!   Woop watertight intersection, FP64 ULP offset, co-located surface merging.
//!
//! Also runs a dense 20,001-ray epsilon sweep and a 200,001-ray stack check.
//!
//! Outputs:
//! - `../artifacts/spliced_blocks_comparison.svg`
//! - `../artifacts/spliced_blocks_comparison_zh.svg`
//! - `../artifacts/spliced_blocks_rays.csv`
//! - `../artifacts/splice_eps_sweep.csv`

#[path = "common/splice.rs"]
mod splice;

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use splice::*;
use verified_optical_tracer::math::Vec3;

const EPS_VISUAL: f64 = 1e-4;
const NUM_RAYS: usize = 41;
const SWEEP_RAYS: usize = 20_001;
const STACK_CHECK_RAYS: usize = 200_001;

struct SweepRow {
    eps: f64,
    skipped: usize,
    punch: usize,
    missed_tir: usize,
    wrong_phys: usize,
}

struct Stats {
    skipped: usize,
    punch: usize,
    missed_tir: usize,
    ver_bad: usize,
    max_dev_clean: f64,
    sweep: Vec<SweepRow>,
    stack_check_bad: usize,
}

#[derive(Copy, Clone, PartialEq, Eq)]
enum Lang {
    En,
    Zh,
}

fn angle(i: usize, n: usize) -> f64 {
    -42.0 + 84.0 * i as f64 / (n - 1) as f64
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
    let source = Vec3::new(-0.38e-3, 0.0, 0.0);

    // --- 41-ray panorama -------------------------------------------------------------
    let mut baseline = Vec::with_capacity(NUM_RAYS);
    let mut verified = Vec::with_capacity(NUM_RAYS);
    for i in 0..NUM_RAYS {
        let d = ray_dir_deg(angle(i, NUM_RAYS));
        baseline.push(trace_baseline(&faces, source, d, EPS_VISUAL));
        verified.push(trace_verified(&scene, source, d));
    }
    let mut max_dev_clean: f64 = 0.0;
    for (b, v) in baseline.iter().zip(&verified) {
        if !b.skipped() {
            let dev = path_deviation(&b.nodes, &v.nodes).expect("clean rays must have equal node counts");
            max_dev_clean = max_dev_clean.max(dev);
        }
    }

    // --- Dense epsilon sweep -------------------------------------------------------------
    let mut sweep = Vec::new();
    for eps in [1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
        let mut row = SweepRow { eps, skipped: 0, punch: 0, missed_tir: 0, wrong_phys: 0 };
        for i in 0..SWEEP_RAYS {
            let b = trace_baseline(&faces, source, ray_dir_deg(angle(i, SWEEP_RAYS)), eps);
            row.skipped += b.skipped() as usize;
            row.punch += b.punch_out() as usize;
            row.missed_tir += b.missed_tir() as usize;
            row.wrong_phys += b.wrong_ior_physics() as usize;
        }
        sweep.push(row);
    }

    // --- Dense verified-kernel stack check ----------------------------------------------
    let mut stack_check_bad = 0;
    for i in 0..STACK_CHECK_RAYS {
        let v = trace_verified(&scene, source, ray_dir_deg(angle(i, STACK_CHECK_RAYS)));
        if !v.stack_restored || v.hit_limit {
            stack_check_bad += 1;
        }
    }

    let stats = Stats {
        skipped: baseline.iter().filter(|b| b.skipped()).count(),
        punch: baseline.iter().filter(|b| b.punch_out()).count(),
        missed_tir: baseline.iter().filter(|b| b.missed_tir()).count(),
        ver_bad: verified.iter().filter(|v| !v.stack_restored || v.hit_limit).count(),
        max_dev_clean,
        sweep,
        stack_check_bad,
    };

    // --- CSVs ----------------------------------------------------------------------------
    let csv_path = artifacts_dir.join("spliced_blocks_rays.csv");
    {
        let mut f = File::create(&csv_path).expect("failed to create spliced_blocks_rays.csv");
        writeln!(
            f,
            "ray_idx,angle_deg,baseline_eps_m,baseline_nodes,baseline_skipped_interface,baseline_punch_out,baseline_missed_tir,verified_nodes,verified_stack_restored,verified_internal_opl_m"
        )
        .unwrap();
        for i in 0..NUM_RAYS {
            let (b, v) = (&baseline[i], &verified[i]);
            writeln!(
                f,
                "{},{:.2},{:e},{},{},{},{},{},{},{:.9e}",
                i,
                angle(i, NUM_RAYS),
                EPS_VISUAL,
                b.nodes.len(),
                b.skipped(),
                b.punch_out(),
                b.missed_tir(),
                v.nodes.len(),
                v.stack_restored,
                v.internal_opl
            )
            .unwrap();
        }
    }
    let sweep_path = artifacts_dir.join("splice_eps_sweep.csv");
    {
        let mut f = File::create(&sweep_path).expect("failed to create splice_eps_sweep.csv");
        writeln!(f, "eps_m,rays,skipped_interface,punch_out,missed_tir,wrong_ior_physics,verified_stack_errors_200001").unwrap();
        for r in &stats.sweep {
            writeln!(
                f,
                "{:e},{},{},{},{},{},{}",
                r.eps, SWEEP_RAYS, r.skipped, r.punch, r.missed_tir, r.wrong_phys, stats.stack_check_bad
            )
            .unwrap();
        }
    }

    println!("=== 3-Medium Spliced Assembly (exactly shared faces) ===");
    println!(
        "Baseline eps=100um, 41 rays : skipped interface {}/41, punch-out {}/41, missed TIR {}/41",
        stats.skipped, stats.punch, stats.missed_tir
    );
    println!(
        "Rays with no skipped face   : max deviation from verified kernel = {:.2e} m",
        stats.max_dev_clean
    );
    for r in &stats.sweep {
        println!(
            "Sweep eps={:e} ({} rays): skipped {} ({:.2}%), punch {} , missed TIR {}",
            r.eps,
            SWEEP_RAYS,
            r.skipped,
            100.0 * r.skipped as f64 / SWEEP_RAYS as f64,
            r.punch,
            r.missed_tir
        );
    }
    println!(
        "Verified kernel             : stack errors {}/41 ; dense check {}/{}",
        stats.ver_bad, stats.stack_check_bad, STACK_CHECK_RAYS
    );

    for (lang, fname) in [
        (Lang::En, "spliced_blocks_comparison.svg"),
        (Lang::Zh, "spliced_blocks_comparison_zh.svg"),
    ] {
        let out_path = artifacts_dir.join(fname);
        write_svg(&out_path, lang, source, &baseline, &verified, &stats);
        println!("Wrote: {}", out_path.display());
    }
}

fn pct(n: usize, d: usize) -> f64 {
    100.0 * n as f64 / d as f64
}

fn write_svg(
    path: &PathBuf,
    lang: Lang,
    source: Vec3,
    baseline: &[BaselineTrace],
    verified: &[VerifiedTrace],
    st: &Stats,
) {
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

    let width = 1440.0f64;
    let height = 940.0f64;

    let panel_x = 44.0;
    let panel_w = 965.0;
    let p1_y = 108.0;
    let p2_y = 524.0;
    let panel_h = 374.0;

    let x_min = -0.68e-3;
    let x_max = 5.12e-3;
    let scale = panel_w / (x_max - x_min);
    let z_span = panel_h / scale;
    let z_min = -0.5 * z_span;

    let map_x = |wx: f64| -> f64 { panel_x + (wx - x_min) * scale };
    let map_z = |wz: f64, py: f64| -> f64 { py + panel_h - (wz - z_min) * scale };

    let n = NUM_RAYS;
    let main_title = if is_zh {
        "三介质共面拼接（三个 STL 实体真实共面共边）：固定 ε 基线 vs 验证内核"
    } else {
        "3-Medium Cemented Splice (3 STL Bodies, Exactly Shared Faces): Fixed-ε Baseline vs Verified Kernel"
    };
    let main_sub = if is_zh {
        format!("{n} 条辐射光线 (-42° ~ +42°) · 介质1 n=1.52 · 三角介质3 n=1.25 (θc=53.1°) · 介质2 n=1.85 (θc=32.7°) · 两个求解器使用同一几何")
    } else {
        format!("{n} radial rays (-42° to +42°) · M1 n=1.52 · triangle M3 n=1.25 (θc=53.1°) · M2 n=1.85 (θc=32.7°) · both solvers see the same geometry")
    };

    let lbl_a = if is_zh { "介质1 · 左块 A (n₁=1.52)" } else { "M1 · Left Block A (n1=1.52)" };
    let lbl_b = if is_zh { "介质2 · 右块 B (n₂=1.85)" } else { "M2 · Right Block B (n2=1.85)" };
    let lbl_t = if is_zh { "介质3 (n₃=1.25)" } else { "M3 (n3=1.25)" };
    let lbl_ptop = if is_zh { "▼ P_top（1+3+2+空气）" } else { "▼ P_top (M1+M3+M2+Air)" };
    let lbl_pbl = if is_zh { "▲ P_bl（1+3+空气）" } else { "▲ P_bl (M1+M3+Air)" };
    let lbl_pbr = if is_zh { "▲ P_br（3+2+空气）" } else { "▲ P_br (M3+M2+Air)" };
    let lbl_src = if is_zh { "点光源" } else { "Point Source" };

    let p1_title = if is_zh {
        "A. 基线：共形双侧面 + 状态折射率 + 固定 ε = 100 µm（沿光线推进，无场景特化代码）"
    } else {
        "A. Baseline: conformal two-sided mesh + IOR state + fixed ε = 100 µm (generic code)"
    };
    let p1_badge = if is_zh {
        format!("跳面 {}/{n} · 穿出 {} · 漏判TIR {}", st.skipped, st.punch, st.missed_tir)
    } else {
        format!("SKIPPED {}/{n} · PUNCH {} · MISSED TIR {}", st.skipped, st.punch, st.missed_tir)
    };
    let p2_title = if is_zh {
        "B. 验证内核：优先级介质栈 + Woop 水密 + ULP 偏移 + 共位面合并"
    } else {
        "B. Verified kernel: priority MediumStack + Woop watertight + ULP offset + co-located merge"
    };
    let p2_badge = if is_zh {
        format!("栈错误 {}/{n} · 密集 {}/{}", st.ver_bad, st.stack_check_bad, STACK_CHECK_RAYS)
    } else {
        format!("STACK ERR {}/{n} · DENSE {}/{}", st.ver_bad, st.stack_check_bad, STACK_CHECK_RAYS)
    };

    let mut svg = String::new();
    svg.push_str(&format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">
  <defs>
    <linearGradient id="bg" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#070d19"/>
      <stop offset="100%" stop-color="#0f172a"/>
    </linearGradient>
    <linearGradient id="glassA" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#38bdf8" stop-opacity="0.20"/>
      <stop offset="100%" stop-color="#0284c7" stop-opacity="0.09"/>
    </linearGradient>
    <linearGradient id="glassB" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#818cf8" stop-opacity="0.22"/>
      <stop offset="100%" stop-color="#4f46e5" stop-opacity="0.10"/>
    </linearGradient>
    <linearGradient id="prismT" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#f59e0b" stop-opacity="0.26"/>
      <stop offset="100%" stop-color="#d97706" stop-opacity="0.12"/>
    </linearGradient>
    <radialGradient id="srcGlow" cx="50%" cy="50%" r="50%">
      <stop offset="0%" stop-color="#fef08a" stop-opacity="1"/>
      <stop offset="45%" stop-color="#f59e0b" stop-opacity="0.75"/>
      <stop offset="100%" stop-color="#f59e0b" stop-opacity="0"/>
    </radialGradient>
    <radialGradient id="leakGlow" cx="50%" cy="50%" r="50%">
      <stop offset="0%" stop-color="#ef4444" stop-opacity="0.50"/>
      <stop offset="100%" stop-color="#ef4444" stop-opacity="0"/>
    </radialGradient>
    <clipPath id="clipP1"><rect x="{panel_x}" y="{p1_y}" width="{panel_w}" height="{panel_h}" rx="8"/></clipPath>
    <clipPath id="clipP2"><rect x="{panel_x}" y="{p2_y}" width="{panel_w}" height="{panel_h}" rx="8"/></clipPath>
  </defs>

  <rect width="{width}" height="{height}" fill="url(#bg)" rx="16"/>
  <text x="44" y="46" fill="#f8fafc" font-family="{font_sans}" font-size="21" font-weight="700">{t_esc}</text>
  <text x="44" y="72" fill="#94a3b8" font-family="{font_sans}" font-size="13">{s_esc}</text>
"##,
        t_esc = xml_escape(main_title),
        s_esc = xml_escape(&main_sub),
    ));

    let draw_blocks = |svg: &mut String, py: f64, clip_id: &str| {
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

        svg.push_str(&format!(
            r##"  <g clip-path="url(#{clip_id})">
    <polygon points="{x0:.2},{zb:.2} {pblx:.2},{pbly:.2} {ptx:.2},{pty:.2} {x0:.2},{zt:.2}" fill="url(#glassA)" stroke="#38bdf8" stroke-width="1.6"/>
    <polygon points="{pbrx:.2},{pbry:.2} {x1:.2},{zb:.2} {x1:.2},{zt:.2} {ptx:.2},{pty:.2}" fill="url(#glassB)" stroke="#818cf8" stroke-width="1.6"/>
    <polygon points="{pblx:.2},{pbly:.2} {pbrx:.2},{pbry:.2} {ptx:.2},{pty:.2}" fill="url(#prismT)" stroke="#fbbf24" stroke-width="2.2"/>
    <circle cx="{ptx:.2}" cy="{pty:.2}" r="4.6" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>
    <circle cx="{pblx:.2}" cy="{pbly:.2}" r="4.2" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>
    <circle cx="{pbrx:.2}" cy="{pbry:.2}" r="4.2" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>
    <text x="{lax:.2}" y="{ly_top:.2}" text-anchor="middle" fill="#7dd3fc" font-family="{font_sans}" font-size="11.6" font-weight="600">{lbl_a}</text>
    <text x="{lbx:.2}" y="{ly_top:.2}" text-anchor="middle" fill="#a5b4fc" font-family="{font_sans}" font-size="11.6" font-weight="600">{lbl_b}</text>
    <text x="{ptx:.2}" y="{ly_t:.2}" text-anchor="middle" fill="#fde68a" font-family="{font_sans}" font-size="10.8" font-weight="700">{lbl_t}</text>
    <text x="{ptx:.2}" y="{pt_lbl_y:.2}" text-anchor="middle" fill="#fbbf24" font-family="{font_mono}" font-size="10.0" font-weight="700">{lbl_ptop}</text>
    <text x="{pblx:.2}" y="{pb_lbl_y:.2}" text-anchor="middle" fill="#fbbf24" font-family="{font_mono}" font-size="9.6">{lbl_pbl}</text>
    <text x="{pbrx:.2}" y="{pb_lbl_y:.2}" text-anchor="middle" fill="#fbbf24" font-family="{font_mono}" font-size="9.6">{lbl_pbr}</text>
  </g>
"##,
            lax = map_x(0.85e-3),
            lbx = map_x(3.15e-3),
            ly_top = zt - 10.0,
            ly_t = zb - 10.0,
            pt_lbl_y = zt - 28.0,
            pb_lbl_y = zb + 16.0,
            lbl_a = xml_escape(lbl_a),
            lbl_b = xml_escape(lbl_b),
            lbl_t = xml_escape(lbl_t),
            lbl_ptop = xml_escape(lbl_ptop),
            lbl_pbl = xml_escape(lbl_pbl),
            lbl_pbr = xml_escape(lbl_pbr),
        ));
    };

    let polyline = |origin: Vec3, nodes: &[Node], final_dir: Vec3, py: f64| -> String {
        let mut pts = format!("{:.2},{:.2} ", map_x(origin.x), map_z(origin.z, py));
        for nd in nodes {
            pts.push_str(&format!("{:.2},{:.2} ", map_x(nd.point.x), map_z(nd.point.z, py)));
        }
        let last = nodes.last().map_or(origin, |nd| nd.point);
        let end = last + final_dir * 0.90e-3;
        pts.push_str(&format!("{:.2},{:.2}", map_x(end.x), map_z(end.z, py)));
        pts
    };

    // ==================== PANEL 1: BASELINE ====================
    svg.push_str(&format!(
        r##"  <rect x="{panel_x}" y="{p1_y}" width="{panel_w}" height="{panel_h}" fill="#0b1222" stroke="#7f1d1d" stroke-width="1.6" rx="8"/>
  <text x="{tx}" y="{ty}" fill="#fca5a5" font-family="{font_sans}" font-size="13.2" font-weight="700">{p1_t}</text>
  <rect x="{bx}" y="{by}" width="300" height="24" fill="#450a0a" stroke="#ef4444" stroke-width="1" rx="12"/>
  <text x="{btx}" y="{bty}" text-anchor="middle" fill="#fecaca" font-family="{font_mono}" font-size="10.8" font-weight="700">{p1_b}</text>
"##,
        tx = panel_x + 10.0,
        ty = p1_y - 10.0,
        bx = panel_x + panel_w - 302.0,
        by = p1_y - 28.0,
        btx = panel_x + panel_w - 152.0,
        bty = p1_y - 12.0,
        p1_t = xml_escape(p1_title),
        p1_b = xml_escape(&p1_badge),
    ));

    draw_blocks(&mut svg, p1_y, "clipP1");
    svg.push_str("  <g clip-path=\"url(#clipP1)\">\n");
    for b in baseline.iter().filter(|b| !b.skipped()) {
        svg.push_str(&format!(
            "    <polyline fill=\"none\" stroke=\"#fbbf24\" stroke-opacity=\"0.38\" stroke-width=\"1.05\" stroke-linejoin=\"round\" points=\"{}\"/>\n",
            polyline(b.origin, &b.nodes, b.final_dir, p1_y)
        ));
    }
    for b in baseline.iter().filter(|b| b.skipped()) {
        let col = if b.missed_tir() {
            "#f97316"
        } else if b.punch_out() {
            "#ef4444"
        } else {
            "#f472b6"
        };
        svg.push_str(&format!(
            "    <polyline fill=\"none\" stroke=\"{col}\" stroke-opacity=\"0.92\" stroke-width=\"1.8\" stroke-linejoin=\"round\" points=\"{}\"/>\n",
            polyline(b.origin, &b.nodes, b.final_dir, p1_y)
        ));
        for f in &b.failures {
            let (lx, ly) = (map_x(f.point.x), map_z(f.point.z, p1_y));
            svg.push_str(&format!(
                "    <circle cx=\"{lx:.2}\" cy=\"{ly:.2}\" r=\"16\" fill=\"url(#leakGlow)\"/>\n    <circle cx=\"{lx:.2}\" cy=\"{ly:.2}\" r=\"3.6\" fill=\"{col}\" stroke=\"#ffffff\" stroke-width=\"1.1\"/>\n"
            ));
        }
    }
    let sx = map_x(source.x);
    let sy1 = map_z(source.z, p1_y);
    svg.push_str(&format!(
        r##"    <circle cx="{sx:.2}" cy="{sy1:.2}" r="13" fill="url(#srcGlow)"/>
    <circle cx="{sx:.2}" cy="{sy1:.2}" r="4.0" fill="#fef9c3" stroke="#f59e0b" stroke-width="1.5"/>
    <text x="{sx:.2}" y="{sly:.2}" text-anchor="middle" fill="#fde68a" font-family="{font_sans}" font-size="11" font-weight="600">{src}</text>
  </g>
"##,
        sly = sy1 + 24.0,
        src = xml_escape(lbl_src),
    ));

    // Colour legend for panel 1
    let legend = if is_zh {
        [("#fbbf24", "未跳面（与内核重合）"), ("#f472b6", "跳过界面"), ("#ef4444", "ε 穿出玻璃"), ("#f97316", "误持 n 漏判 TIR")]
    } else {
        [("#fbbf24", "no skip (matches kernel)"), ("#f472b6", "skipped interface"), ("#ef4444", "ε punched out"), ("#f97316", "wrong n → missed TIR")]
    };
    let mut lx = panel_x + 14.0;
    let ly = p1_y + panel_h - 14.0;
    for (col, txt) in legend {
        svg.push_str(&format!(
            "  <line x1=\"{lx:.1}\" y1=\"{y1:.1}\" x2=\"{lx2:.1}\" y2=\"{y1:.1}\" stroke=\"{col}\" stroke-width=\"3\"/>\n  <text x=\"{tx:.1}\" y=\"{ly:.1}\" fill=\"#cbd5e1\" font-family=\"{font_sans}\" font-size=\"11\">{t}</text>\n",
            y1 = ly - 4.0,
            lx2 = lx + 22.0,
            tx = lx + 28.0,
            t = xml_escape(txt)
        ));
        lx += 28.0 + txt.chars().map(|c| if c.is_ascii() { 6.4 } else { 11.5 }).sum::<f64>() + 26.0;
    }

    // ==================== PANEL 2: VERIFIED ====================
    svg.push_str(&format!(
        r##"  <rect x="{panel_x}" y="{p2_y}" width="{panel_w}" height="{panel_h}" fill="#0b1222" stroke="#065f46" stroke-width="1.6" rx="8"/>
  <text x="{tx}" y="{ty}" fill="#6ee7b7" font-family="{font_sans}" font-size="13.2" font-weight="700">{p2_t}</text>
  <rect x="{bx}" y="{by}" width="300" height="24" fill="#022c22" stroke="#10b981" stroke-width="1" rx="12"/>
  <text x="{btx}" y="{bty}" text-anchor="middle" fill="#a7f3d0" font-family="{font_mono}" font-size="10.8" font-weight="700">{p2_b}</text>
"##,
        tx = panel_x + 10.0,
        ty = p2_y - 10.0,
        bx = panel_x + panel_w - 302.0,
        by = p2_y - 28.0,
        btx = panel_x + panel_w - 152.0,
        bty = p2_y - 12.0,
        p2_t = xml_escape(p2_title),
        p2_b = xml_escape(&p2_badge),
    ));
    draw_blocks(&mut svg, p2_y, "clipP2");
    svg.push_str("  <g clip-path=\"url(#clipP2)\">\n");
    for v in verified {
        svg.push_str(&format!(
            "    <polyline fill=\"none\" stroke=\"#10b981\" stroke-opacity=\"0.68\" stroke-width=\"1.25\" stroke-linejoin=\"round\" points=\"{}\"/>\n",
            polyline(v.origin, &v.nodes, v.final_dir, p2_y)
        ));
    }
    let sy2 = map_z(source.z, p2_y);
    svg.push_str(&format!(
        r##"    <circle cx="{sx:.2}" cy="{sy2:.2}" r="13" fill="url(#srcGlow)"/>
    <circle cx="{sx:.2}" cy="{sy2:.2}" r="4.0" fill="#fef9c3" stroke="#f59e0b" stroke-width="1.5"/>
    <text x="{sx:.2}" y="{sly:.2}" text-anchor="middle" fill="#fde68a" font-family="{font_sans}" font-size="11" font-weight="600">{src}</text>
  </g>
"##,
        sly = sy2 + 24.0,
        src = xml_escape(lbl_src),
    ));

    // ==================== RIGHT SIDEBAR ====================
    let rx = 1034.0;
    let rw = 366.0;
    let side_title = if is_zh { "固定 ε 的失效机理与死区" } else { "Why Fixed ε Fails, and How Much" };
    let side_sub = if is_zh { "三个实体共面共边，无内缩、无重叠" } else { "3 bodies share faces exactly (no inset/overlap)" };
    let d1_title = if is_zh { "1. 机理示意（非实测）：越过薄介质3" } else { "1. Mechanism sketch (not data)" };
    let d1_air = if is_zh { "空气 (n=1.0)" } else { "Air (n=1.0)" };
    let d1_a = if is_zh { "介质1 1.52" } else { "M1 1.52" };
    let d1_b = if is_zh { "介质2 1.85" } else { "M2 1.85" };
    let d1_t = if is_zh { "介质3 (1.25)" } else { "M3 (1.25)" };
    let d1_l1 = if is_zh { "ε 跳过右斜面" } else { "ε jumps M3 exit" };
    let d1_l2 = if is_zh { "仍按 1.25 算 → 漏判 TIR" } else { "still n=1.25 → no TIR" };

    let d2_title = if is_zh {
        format!("2. ε 扫描（{} 条光线，同一几何）", SWEEP_RAYS)
    } else {
        format!("2. ε sweep ({} rays, same geometry)", SWEEP_RAYS)
    };
    let mut d2_lines: Vec<String> = st
        .sweep
        .iter()
        .map(|r| {
            if is_zh {
                format!(
                    "ε={:<5e} 跳面 {:>5.2}% · 穿出 {:>4.2}% · TIR {:>4.2}%",
                    r.eps,
                    pct(r.skipped, SWEEP_RAYS),
                    pct(r.punch, SWEEP_RAYS),
                    pct(r.missed_tir, SWEEP_RAYS)
                )
            } else {
                format!(
                    "ε={:<5e} skip {:>5.2}% · punch {:>4.2}% · TIR {:>4.2}%",
                    r.eps,
                    pct(r.skipped, SWEEP_RAYS),
                    pct(r.punch, SWEEP_RAYS),
                    pct(r.missed_tir, SWEEP_RAYS)
                )
            }
        })
        .collect();
    d2_lines.push(if is_zh {
        "死区随 ε 缩小，但锐角顶点处任何固定 ε 都有死区".to_string()
    } else {
        "Shrinks with ε, but never zero at a sharp vertex".to_string()
    });

    let sc_title = if is_zh { format!("实测（本图 {n} 条光线）") } else { format!("Measured ({n} rays in this figure)") };
    let sc_leg_h = if is_zh { "基线 ε = 100 µm：" } else { "Baseline ε = 100 µm:" };
    let sc_leg = if is_zh {
        [
            format!("• 跳过界面 : {} / {n} ({:.1}%)", st.skipped, pct(st.skipped, n)),
            format!("• ε 穿出玻璃 : {} / {n}", st.punch),
            format!("• 误持 n 漏判 TIR : {} / {n}", st.missed_tir),
            format!("• 未跳面光线与内核偏差 ≤ {:.1e} m", st.max_dev_clean),
        ]
    } else {
        [
            format!("• Skipped interface : {} / {n} ({:.1}%)", st.skipped, pct(st.skipped, n)),
            format!("• ε punch-out      : {} / {n}", st.punch),
            format!("• Missed TIR       : {} / {n}", st.missed_tir),
            format!("• Clean rays vs kernel ≤ {:.1e} m", st.max_dev_clean),
        ]
    };
    let sc_ver_h = if is_zh { "验证内核：" } else { "Verified kernel:" };
    let sc_ver_1 = if is_zh {
        format!("• 介质栈错误 : {} / {n}", st.ver_bad)
    } else {
        format!("• Stack errors : {} / {n}", st.ver_bad)
    };
    let sc_ver_2 = if is_zh {
        format!("• 密集扫描 : {} / {}", st.stack_check_bad, STACK_CHECK_RAYS)
    } else {
        format!("• Dense sweep  : {} / {}", st.stack_check_bad, STACK_CHECK_RAYS)
    };
    let footer = if is_zh {
        "最小论证样例（非生产级追迹器）· 由 rust/examples/generate_splice_visual.rs 生成 · 基线与内核共享同一几何 · 基线不含场景特化分支"
    } else {
        "Minimal worked example, not a production tracer · generated by rust/examples/generate_splice_visual.rs · shared geometry · no scene-specific baseline code"
    };

    svg.push_str(&format!(
        r##"  <rect x="{rx}" y="{p1_y}" width="{rw}" height="790" fill="#0b1222" stroke="#1e293b" stroke-width="1.5" rx="10"/>
  <text x="{rtx}" y="140" fill="#f8fafc" font-family="{font_sans}" font-size="15.5" font-weight="700">{side_title_esc}</text>
  <text x="{rtx}" y="161" fill="#94a3b8" font-family="{font_sans}" font-size="11.8">{side_sub_esc}</text>

  <rect x="{ix}" y="178" width="326" height="226" fill="#0f172a" stroke="#7f1d1d" stroke-width="1.2" rx="8"/>
  <text x="{itx}" y="199" fill="#fca5a5" font-family="{font_mono}" font-size="11.0" font-weight="700">{d1_t_esc}</text>
  <polygon points="1074,384 1146,384 1216,258 1074,258" fill="#38bdf8" fill-opacity="0.16" stroke="#38bdf8" stroke-width="1.2"/>
  <polygon points="1286,384 1358,384 1358,258 1216,258" fill="#818cf8" fill-opacity="0.16" stroke="#818cf8" stroke-width="1.2"/>
  <polygon points="1146,384 1286,384 1216,258" fill="#f59e0b" fill-opacity="0.25" stroke="#fbbf24" stroke-width="2.0"/>
  <circle cx="1216" cy="258" r="4.5" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>
  <text x="1140" y="246" text-anchor="middle" fill="#fde68a" font-family="{font_mono}" font-size="9.6">{d1_air_esc}</text>
  <text x="1114" y="322" text-anchor="middle" fill="#7dd3fc" font-family="{font_mono}" font-size="9.5">{d1_a_esc}</text>
  <text x="1318" y="322" text-anchor="middle" fill="#a5b4fc" font-family="{font_mono}" font-size="9.5">{d1_b_esc}</text>
  <text x="1216" y="366" text-anchor="middle" fill="#fde68a" font-family="{font_mono}" font-size="9.8">{d1_t_lbl_esc}</text>
  <line x1="1084" y1="308" x2="1196" y2="294" stroke="#fbbf24" stroke-width="2.2"/>
  <line x1="1196" y1="294" x2="1244" y2="258" stroke="#f97316" stroke-width="2.3" stroke-dasharray="4,3"/>
  <line x1="1244" y1="258" x2="1272" y2="220" stroke="#f97316" stroke-width="2.3"/>
  <circle cx="1196" cy="294" r="3.6" fill="#fbbf24"/>
  <circle cx="1244" cy="258" r="4.2" fill="#f97316" stroke="#fff" stroke-width="1"/>
  <text x="1306" y="228" text-anchor="middle" fill="#fed7aa" font-family="{font_mono}" font-size="9.4" font-weight="700">{d1_l1_esc}</text>
  <text x="1306" y="242" text-anchor="middle" fill="#fca5a5" font-family="{font_mono}" font-size="9.2">{d1_l2_esc}</text>

  <rect x="{ix}" y="420" width="326" height="222" fill="#0f172a" stroke="#065f46" stroke-width="1.2" rx="8"/>
  <text x="{itx}" y="444" fill="#6ee7b7" font-family="{font_mono}" font-size="11.2" font-weight="700">{d2_title_esc}</text>
"##,
        rtx = rx + 20.0,
        ix = rx + 20.0,
        itx = rx + 34.0,
        side_title_esc = xml_escape(side_title),
        side_sub_esc = xml_escape(side_sub),
        d1_t_esc = xml_escape(d1_title),
        d1_air_esc = xml_escape(d1_air),
        d1_a_esc = xml_escape(d1_a),
        d1_b_esc = xml_escape(d1_b),
        d1_t_lbl_esc = xml_escape(d1_t),
        d1_l1_esc = xml_escape(d1_l1),
        d1_l2_esc = xml_escape(d1_l2),
        d2_title_esc = xml_escape(&d2_title),
    ));
    for (k, line) in d2_lines.iter().enumerate() {
        let (y, col, w, fam, fs) = if k + 1 == d2_lines.len() {
            (612.0, "#fde68a", "700", font_sans, 11.0)
        } else {
            (474.0 + 24.0 * k as f64, "#e2e8f0", "400", font_mono, 10.6)
        };
        svg.push_str(&format!(
            "  <text x=\"{x}\" y=\"{y}\" fill=\"{col}\" font-family=\"{fam}\" font-size=\"{fs}\" font-weight=\"{w}\" xml:space=\"preserve\">{t}</text>\n",
            x = rx + 34.0,
            t = xml_escape(line)
        ));
    }

    svg.push_str(&format!(
        r##"  <rect x="{ix}" y="658" width="326" height="222" fill="#0f172a" stroke="#334155" stroke-width="1.2" rx="8"/>
  <text x="{itx}" y="683" fill="#f8fafc" font-family="{font_sans}" font-size="13.5" font-weight="700">{sc_title_esc}</text>
  <text x="{itx}" y="708" fill="#fca5a5" font-family="{font_sans}" font-size="12" font-weight="700">{sc_leg_h_esc}</text>
  <text x="{itx2}" y="728" fill="#fca5a5" font-family="{font_mono}" font-size="11" xml:space="preserve">{l0}</text>
  <text x="{itx2}" y="746" fill="#fca5a5" font-family="{font_mono}" font-size="11" xml:space="preserve">{l1}</text>
  <text x="{itx2}" y="764" fill="#fdba74" font-family="{font_mono}" font-size="11" xml:space="preserve">{l2}</text>
  <text x="{itx2}" y="782" fill="#e2e8f0" font-family="{font_mono}" font-size="11" xml:space="preserve">{l3}</text>
  <line x1="{itx}" y1="798" x2="1364" y2="798" stroke="#1e293b" stroke-width="1"/>
  <text x="{itx}" y="820" fill="#6ee7b7" font-family="{font_sans}" font-size="12" font-weight="700">{sc_ver_h_esc}</text>
  <text x="{itx2}" y="842" fill="#a7f3d0" font-family="{font_mono}" font-size="11" xml:space="preserve">{v1}</text>
  <text x="{itx2}" y="862" fill="#a7f3d0" font-family="{font_mono}" font-size="11" xml:space="preserve">{v2}</text>

  <text x="44" y="922" fill="#64748b" font-family="{font_mono}" font-size="10.5">{f_esc}</text>
</svg>
"##,
        ix = rx + 20.0,
        itx = rx + 34.0,
        itx2 = rx + 40.0,
        sc_title_esc = xml_escape(&sc_title),
        sc_leg_h_esc = xml_escape(sc_leg_h),
        l0 = xml_escape(&sc_leg[0]),
        l1 = xml_escape(&sc_leg[1]),
        l2 = xml_escape(&sc_leg[2]),
        l3 = xml_escape(&sc_leg[3]),
        sc_ver_h_esc = xml_escape(sc_ver_h),
        v1 = xml_escape(&sc_ver_1),
        v2 = xml_escape(&sc_ver_2),
        f_esc = xml_escape(footer),
    ));

    let mut f = File::create(path).expect("failed to create spliced_blocks_comparison svg");
    f.write_all(svg.as_bytes()).unwrap();
}
