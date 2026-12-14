//! High-cycle fatigue of the smooth material: the stress cycle of a load and the Goodman line.

/// Stress amplitude and mean (MPa) of a load that cycles up to a peak of `peak_mpa`: from 0 to the peak
/// (pulsating), or between minus and plus the peak (`reversed`).
pub fn cycle(peak_mpa: f64, reversed: bool) -> (f64, f64) {
    if reversed { (peak_mpa, 0.0) } else { (0.5 * peak_mpa, 0.5 * peak_mpa) }
}

/// The Goodman safety factor, tensile mean stress only: 1 / (amplitude / endurance limit + mean / tensile
/// strength); with no mean stress it is endurance limit / amplitude. None when a mean stress needs the
/// tensile strength and there is none; infinite when nothing cycles.
pub fn goodman(amplitude_mpa: f64, mean_mpa: f64, endurance_mpa: f64, tensile_mpa: Option<f64>) -> Option<f64> {
    let demand = amplitude_mpa / endurance_mpa + if mean_mpa > 0.0 { mean_mpa / tensile_mpa? } else { 0.0 };
    Some(if demand > 0.0 { 1.0 / demand } else { f64::INFINITY })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn goodman_line() {
        let (a, m) = cycle(100.0, false);
        assert_eq!((a, m), (50.0, 50.0));
        // 1 / (50/200 + 50/400) = 1 / 0.375
        assert!((goodman(a, m, 200.0, Some(400.0)).unwrap() - 1.0 / 0.375).abs() < 1e-12);
        assert_eq!(goodman(100.0, 0.0, 200.0, None), Some(2.0));
        assert_eq!(goodman(a, m, 200.0, None), None);
    }
}
