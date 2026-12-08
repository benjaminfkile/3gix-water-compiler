//! The material of the water sheet (W5 brief item 5, `matter-format.md`
//! sections 13.2 and 13.3).
//!
//! Bands are long to short wavelength, taken at their centers 650, 550,
//! and 450 nm.
//!
//! At ocean vertices, from coarse kind 4: the albedo of a band is `pi`
//! times the remote sensing reflectance of the band, clamped to 0 and 1
//! ([`ocean_albedo`]); the extinction is
//! `k = k_w + m (K - K_w490)`, clamped below at `k_w` ([`ocean_extinction`]),
//! where `K` is the sampled diffuse attenuation at 490 nm. The relation
//! and all seven numbers are Austin and Petzold's own: "Spectral dependence
//! of the diffuse attenuation coefficient of light in ocean waters",
//! Optical Engineering 25(3) (1986), Table 4, read from the 1984 SPIE
//! printing reproduced in SIO Ref. 87-18: the ratios `m` ([`M`]) and their
//! pure water attenuations `k_w` ([`K_W`]) at the band centers, and
//! `K_w490` ([`K_W490`]).
//!
//! Limit: the paper gives the relation for an attenuation at 490 nm below
//! 0.16 per meter. Above that the module still applies it.
//!
//! At lake and river vertices: [`FRESH_ALBEDO`] and [`FRESH_EXTINCTION`],
//! placeholders until fresh water has measured optics.

use gx_core::detmath;

/// `m` per band (650, 550, 450 nm): Austin and Petzold, Table 4.
pub const M: [f64; 3] = [0.7300, 0.5860, 1.4158];

/// Diffuse attenuation of pure water per band (650, 550, 450 nm), per
/// meter: Austin and Petzold, Table 4.
pub const K_W: [f64; 3] = [0.3559, 0.0640, 0.0176];

/// Diffuse attenuation of pure water at 490 nm, per meter: Austin and
/// Petzold.
pub const K_W490: f64 = 0.0224;

/// Albedo of lake and river water per band, long to short. A placeholder
/// (a clear lake) until fresh water has measured optics.
pub const FRESH_ALBEDO: [f64; 3] = [0.02, 0.05, 0.04];

/// Extinction of lake and river water per band, per meter, long to short.
/// A placeholder (a clear lake) until fresh water has measured optics.
pub const FRESH_EXTINCTION: [f64; 3] = [0.6, 0.25, 0.3];

/// Roughness of the water's top, 0 to 1.
pub const ROUGHNESS: f64 = 0.02;

/// Radiating temperature of the top, kelvin: a constant until a later
/// task has measured temperatures.
pub const TEMPERATURE: f32 = 288.0;

/// Density of sea water, kg/m^3, for a tile whose wet vertices are mostly
/// ocean.
pub const SEA_DENSITY: f32 = 1025.0;

/// Refractive index of sea water.
pub const SEA_REFRACTIVE_INDEX: f32 = 1.34;

/// Density of fresh water, kg/m^3.
pub const FRESH_DENSITY: f32 = 1000.0;

/// Refractive index of fresh water.
pub const FRESH_REFRACTIVE_INDEX: f32 = 1.333;

/// `value` in 0 to 1 as a stored byte: `round(value * 255)`, half up,
/// clamped to 0 to 255.
pub fn byte(value: f64) -> u8 {
    (value * 255.0 + 0.5).floor().clamp(0.0, 255.0) as u8
}

/// `value` in 0 to 1 as a stored 16 bit albedo value (`matter-format.md`
/// section 13.3, sheet tiles of version 3): `round(value * 65535)`, half
/// up, clamped to 0 to 65535.
pub fn albedo16(value: f64) -> u16 {
    (value * 65535.0 + 0.5).floor().clamp(0.0, 65535.0) as u16
}

/// Albedo per band from the remote sensing reflectances (per steradian).
pub fn ocean_albedo(rrs: [f64; 3]) -> [f64; 3] {
    rrs.map(|r| (core::f64::consts::PI * r).clamp(0.0, 1.0))
}

/// Extinction per band, per meter, from the diffuse attenuation at 490 nm.
pub fn ocean_extinction(kd490: f64) -> [f64; 3] {
    let mut k = [0.0; 3];
    for b in 0..3 {
        let x = K_W[b] + M[b] * (kd490 - K_W490);
        k[b] = if x < K_W[b] { K_W[b] } else { x };
    }
    k
}

/// The clarity codes of `matter-format.md` section 13.3: code `v` in 1 to
/// 255 stands for an extinction of `10^((v - 160) / 32)` per meter. The
/// code of an extinction is the nearest in that logarithmic scale,
/// computed against thresholds from `gx_core::detmath::exp`, so the same
/// on every machine.
pub struct ClarityCodes {
    /// `thresholds[v - 1]` is the extinction between codes `v` and `v + 1`.
    thresholds: [f64; 254],
}

impl Default for ClarityCodes {
    fn default() -> Self {
        Self::new()
    }
}

impl ClarityCodes {
    /// The thresholds.
    pub fn new() -> ClarityCodes {
        let ln10 = core::f64::consts::LN_10;
        let mut thresholds = [0.0; 254];
        for (i, t) in thresholds.iter_mut().enumerate() {
            let v = (i + 1) as f64;
            *t = detmath::exp((v + 0.5 - 160.0) / 32.0 * ln10);
        }
        ClarityCodes { thresholds }
    }

    /// The code of extinction `k` per meter (positive), 1 to 255.
    pub fn code(&self, k: f64) -> u8 {
        let n = self.thresholds.partition_point(|&t| t <= k);
        (n + 1) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_round_trip_the_scale() {
        let c = ClarityCodes::new();
        for v in 1..=255u8 {
            let k = 10f64.powf((f64::from(v) - 160.0) / 32.0);
            assert_eq!(c.code(k), v);
        }
        assert_eq!(c.code(1e-9), 1);
        assert_eq!(c.code(1e9), 255);
        assert_eq!(c.code(1.0), 160);
    }

    #[test]
    fn extinction_is_clamped_at_pure_water() {
        assert_eq!(ocean_extinction(0.0), K_W);
        let k = ocean_extinction(0.1);
        for b in 0..3 {
            assert!((k[b] - (K_W[b] + M[b] * (0.1 - K_W490))).abs() < 1e-15);
        }
        assert_eq!(
            ocean_albedo([0.5, -0.1, 0.01]),
            [1.0, 0.0, core::f64::consts::PI * 0.01]
        );
        assert_eq!(byte(ROUGHNESS), 5);
    }
}
