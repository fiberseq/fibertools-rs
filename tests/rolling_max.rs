//! The one-pass rolling max matches scanning every window.

use fibertools_rs::subcommands::pileup::{FireTrack, FireTrackOptions};
use rand::{rngs::StdRng, Rng, SeedableRng};

#[test]
fn rolling_max_matches_window_scan() {
    let mut rng = StdRng::seed_from_u64(1);
    for window in [0, 1, 2, 3, 33, 200, 5000] {
        let opts = FireTrackOptions {
            no_nuc: true,
            no_msp: true,
            m6a: false,
            cpg: false,
            callable_fibers: false,
            shuffle: false,
            random_shuffle: false,
            shuffle_seed: None,
            rolling_max: Some(window),
            track_fire_elements: false,
        };
        let mut track = FireTrack::new("chr1".to_string(), 0, 1000, opts, &None);
        // few distinct values, so ties are common
        for score in track.scores.iter_mut() {
            *score = rng.gen_range(-1..5) as f32;
        }
        let half = window / 2;
        let expected: Vec<f32> = (0..track.track_len)
            .map(|i| {
                let end = (i + half).min(track.track_len);
                let scores = &track.scores[i.saturating_sub(half)..end];
                scores.iter().copied().fold(-1.0, f32::max)
            })
            .collect();
        assert_eq!(
            track.calculate_rolling_max_score(),
            expected,
            "window {window}"
        );
    }
}
