//! The tide as sheet rhythms (W5 brief item 6, `matter-format.md` section
//! 13.4).
//!
//! Every tile with ocean vertices carries the same [`RHYTHMS`] rhythms: the
//! constituents of coarse kind 3 except `S1`, in ascending rate. A sheet's
//! time counts from the Unix epoch. With `R` and `Q` the in-phase and
//! quadrature parts of a constituent at a place (meters) and `V` its
//! equilibrium argument at 1970-01-01 00:00 UTC, the height is
//! `R cos(w t + V) + Q sin(w t + V)`, so the stored terms are
//! `a = R cos V + Q sin V` and `b = Q cos V - R sin V` ([`terms`]).
//!
//! `V` comes from the mean longitudes at the Unix epoch, with `T` in Julian
//! centuries from J2000 (`T = -10957.5 / 36525`, the difference between
//! universal and terrestrial time ignored): `s = 218.3164477 +
//! 481267.88123421 T`, `h = 280.4664567 + 36000.76982779 T`,
//! `p = 83.3532465 + 4069.0137287 T`, `p1 = 282.94 + 1.7192 T` (degrees),
//! combined per constituent as [`Constituent::argument`] says. Cosine and
//! sine come from `gx_core::detmath`, so they are the same bits everywhere.
//!
//! Known limit: no nodal corrections. The amplitudes of the lunar terms
//! vary by a few percent, the diurnal ones by more, over 18.6 years.

use core::f64::consts::PI;

use gx_core::detmath;
use water_tiles::coarse::{sea_ice, CONSTITUENTS};

/// Rhythms a tile with ocean carries.
pub const RHYTHMS: usize = 16;

/// Julian centuries from J2000 at 1970-01-01 00:00 UTC.
pub const T_EPOCH: f64 = -10957.5 / 36525.0;

/// One tidal constituent: its name in [`CONSTITUENTS`], its rate, and the
/// multipliers of its equilibrium argument.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Constituent {
    /// The name, as in [`CONSTITUENTS`].
    pub name: &'static str,
    /// Rate, degrees per hour.
    pub degrees_per_hour: f64,
    /// Multipliers of `s`, `h`, `p`, `p1` and a constant in degrees:
    /// `V = n_s s + n_h h + n_p p + n_p1 p1 + c`.
    pub argument: [f64; 5],
}

const fn c(name: &'static str, degrees_per_hour: f64, argument: [f64; 5]) -> Constituent {
    Constituent {
        name,
        degrees_per_hour,
        argument,
    }
}

/// The constituents in ascending rate (rhythm order), `argument` as
/// `[s, h, p, p1, constant]`.
pub const TABLE: [Constituent; RHYTHMS] = [
    c(
        "SA",
        sea_ice::W1_DEGREES_PER_HOUR,
        [0.0, 1.0, 0.0, 0.0, 0.0],
    ),
    c(
        "SSA",
        sea_ice::W2_DEGREES_PER_HOUR,
        [0.0, 2.0, 0.0, 0.0, 0.0],
    ),
    c("MM", 0.5443747, [1.0, 0.0, -1.0, 0.0, 0.0]),
    c("MF", 1.0980331, [2.0, 0.0, 0.0, 0.0, 0.0]),
    c("Q1", 13.3986609, [-3.0, 1.0, 1.0, 0.0, -90.0]),
    c("O1", 13.9430356, [-2.0, 1.0, 0.0, 0.0, -90.0]),
    c("P1", 14.9589314, [0.0, -1.0, 0.0, 0.0, -90.0]),
    c("K1", 15.0410686, [0.0, 1.0, 0.0, 0.0, 90.0]),
    c("J1", 15.5854433, [1.0, 1.0, -1.0, 0.0, 90.0]),
    c("2N2", 27.8953548, [-4.0, 2.0, 2.0, 0.0, 0.0]),
    c("N2", 28.4397295, [-3.0, 2.0, 1.0, 0.0, 0.0]),
    c("M2", 28.9841042, [-2.0, 2.0, 0.0, 0.0, 0.0]),
    c("T2", 29.9589333, [0.0, -1.0, 0.0, 1.0, 0.0]),
    c("S2", 30.0, [0.0, 0.0, 0.0, 0.0, 0.0]),
    c("K2", 30.0821373, [0.0, 2.0, 0.0, 0.0, 0.0]),
    c("M4", 57.9682084, [-4.0, 4.0, 0.0, 0.0, 0.0]),
];

/// The mean longitudes `s`, `h`, `p`, `p1` at 1970-01-01 00:00 UTC,
/// degrees.
pub fn mean_longitudes() -> [f64; 4] {
    let t = T_EPOCH;
    [
        218.3164477 + 481267.88123421 * t,
        280.4664567 + 36000.76982779 * t,
        83.3532465 + 4069.0137287 * t,
        282.94 + 1.7192 * t,
    ]
}

impl Constituent {
    /// The rate, radians per second.
    pub fn rate(&self) -> f64 {
        sea_ice::radians_per_second(self.degrees_per_hour)
    }

    /// The equilibrium argument `V` at the Unix epoch, degrees reduced to
    /// 0 to 360.
    pub fn equilibrium_degrees(&self) -> f64 {
        let l = mean_longitudes();
        let a = self.argument;
        let v = a[0] * l[0] + a[1] * l[1] + a[2] * l[2] + a[3] * l[3] + a[4];
        v - 360.0 * (v / 360.0).floor()
    }

    /// `(cos V, sin V)`.
    pub fn equilibrium(&self) -> (f64, f64) {
        let v = self.equilibrium_degrees() * (PI / 180.0);
        (detmath::cos(v), detmath::sin(v))
    }

    /// The index of the constituent in [`CONSTITUENTS`] (the channel order
    /// of coarse kind 3).
    pub fn channel_index(&self) -> usize {
        CONSTITUENTS
            .iter()
            .position(|&n| n == self.name)
            .expect("every rhythm constituent is a kind 3 constituent")
    }
}

/// The rhythm rates, radians per second, in rhythm order.
pub fn rates() -> Vec<f64> {
    TABLE.iter().map(Constituent::rate).collect()
}

/// `(cos V, sin V)` of every constituent in rhythm order.
pub fn equilibria() -> [(f64, f64); RHYTHMS] {
    let mut out = [(0.0, 0.0); RHYTHMS];
    for (o, k) in out.iter_mut().zip(TABLE.iter()) {
        *o = k.equilibrium();
    }
    out
}

/// The stored terms `(a, b)` of in-phase `r` and quadrature `q` parts with
/// equilibrium `(cos V, sin V)`.
pub fn terms(r: f64, q: f64, (cv, sv): (f64, f64)) -> (f64, f64) {
    (r * cv + q * sv, q * cv - r * sv)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rates_ascend_and_s1_is_left_out() {
        assert!(TABLE
            .windows(2)
            .all(|w| w[0].degrees_per_hour < w[1].degrees_per_hour));
        assert!(TABLE.iter().all(|k| k.name != "S1"));
        let mut names: Vec<usize> = TABLE.iter().map(Constituent::channel_index).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), RHYTHMS);
        assert!((T_EPOCH + 0.3).abs() < 1e-15);
    }

    /// Two constituents by hand: `M2` is `2h - 2s`, `K1` is `h + 90`.
    #[test]
    fn tide_formula_by_hand() {
        let t: f64 = -0.3;
        let s = 218.3164477 + 481267.88123421 * t;
        let h = 280.4664567 + 36000.76982779 * t;
        for (name, v) in [("M2", 2.0 * h - 2.0 * s), ("K1", h + 90.0)] {
            let k = TABLE.iter().find(|k| k.name == name).unwrap();
            let want = v.rem_euclid(360.0);
            assert!((k.equilibrium_degrees() - want).abs() < 1e-9, "{name}");
            let (cv, sv) = k.equilibrium();
            assert!((cv - want.to_radians().cos()).abs() < 1e-12);
            assert!((sv - want.to_radians().sin()).abs() < 1e-12);
            // The height from the terms equals R cos(w t + V) + Q sin(w t + V).
            let (r, q) = (0.7, -0.3);
            let (a, b) = terms(r, q, (cv, sv));
            for secs in [0.0, 3600.0, 1.0e9] {
                let wt = k.rate() * secs;
                let got = a * wt.cos() + b * wt.sin();
                let phase = wt + want.to_radians();
                let direct = r * phase.cos() + q * phase.sin();
                assert!((got - direct).abs() < 1e-9, "{name} {secs}");
            }
        }
        // M2 at 1970-01-01: 2h - 2s by hand, reduced.
        let m2 = TABLE[11];
        assert_eq!(m2.name, "M2");
        let by_hand: f64 =
            2.0 * (280.4664567 - 10800.230948337) - 2.0 * (218.3164477 - 144380.364370263);
        assert!((m2.equilibrium_degrees() - by_hand.rem_euclid(360.0)).abs() < 1e-6);
    }
}
