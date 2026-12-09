//! Analytical range planning with the paper's link-budget / SNR model:
//! prints predicted SNR versus range for a 20% reflectivity target and the
//! amplifier-noise penalty at the paper's operating point.
//!
//! Run with: `cargo run --example snr_budget`

use fmcw_lidar_sdk::snr::LinkBudget;
use fmcw_lidar_sdk::SensorConfig;

fn main() {
    let lb = LinkBudget::default();
    println!("FMCW link budget (paper operating point)");
    println!(
        "  PTX {:.0} uW | PLO {:.1} uW | eta_p {} | RPD {} A/W | kappa {}",
        lb.p_tx_w * 1e6,
        lb.p_lo_w * 1e6,
        lb.eta_p,
        lb.responsivity_a_per_w,
        lb.kappa,
    );
    println!(
        "  beam waist {:.2} mm @ {:.1} m, Rayleigh range {:.1} m",
        lb.beam.waist_m * 1e3,
        lb.beam.waist_position_m,
        lb.beam.rayleigh_m,
    );
    println!(
        "  SNR penalty vs shot-noise limit: {:.1} dB (paper: -5.6 dB)\n",
        lb.snr_penalty_db()
    );

    println!(
        "{:>8} {:>14} {:>12} {:>12} {:>10}",
        "range", "PRX [pW]", "SNR [dB]", "N_e", "w(z) [mm]"
    );
    for &z in &[4.0, 7.2, 11.1, 15.0, 25.0, 40.0, 65.0] {
        let p_rx = lb.received_power(z);
        let n_e = lb.photoelectrons(z);
        let w = lb.beam.radius_at(z);
        println!(
            "{:>6.1} m {:>14.3} {:>12.1} {:>12.2e} {:>10.2}",
            z,
            p_rx * 1e12,
            lb.snr_db(z),
            n_e,
            w * 1e3,
        );
    }

    // Detection-range estimate: the range at which SNR crosses a threshold.
    let threshold_db = 10.0;
    let mut r_detect = None;
    for z_int in 1..200 {
        if lb.snr_db(z_int as f64) < threshold_db {
            r_detect = Some(z_int as f64);
            break;
        }
    }
    match r_detect {
        Some(r) => println!(
            "\nPredicted detection range for a 20% Lambertian target at SNR >= {threshold_db:.0} dB: ~{r:.0} m"
        ),
        None => println!("\nSNR stays above {threshold_db:.0} dB beyond 200 m"),
    }

    // Velocity precision is integration-time limited, independent of range.
    let cfg = SensorConfig::default();
    println!(
        "Velocity resolution (lambda/2T): {:.1} mm/s | range resolution (c/2B): {:.1} mm",
        cfg.velocity_resolution_mps() * 1e3,
        cfg.range_resolution_m() * 1e3,
    );
}
