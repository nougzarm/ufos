use criterion::{black_box, criterion_group, criterion_main, Criterion};
use ufos::params::Level1Config;
use ufos::scheme::traits::SignatureScheme;
use ufos::scheme::UFOs;

type UfosLevel1 = UFOs<31, 61, Level1Config, 5, 5, 1, 1, 4>;

fn bench_ufos_operations(c: &mut Criterion) {
    let scheme = UfosLevel1::new();
    let message = b"Benchmark message for UFOs post-quantum signature scheme";

    // Pré-génération hors mesure pour isoler sign et verify
    let (sk, pk) = scheme.keygen();
    let signature = scheme.sign(&sk, &message.to_vec());

    let mut group = c.benchmark_group("UFOs_Level1");
    group.sample_size(15);

    // 1. Génération de paire de clés
    group.bench_function("keygen", |b| {
        b.iter(|| {
            black_box(scheme.keygen());
        })
    });

    group.bench_function("sign", |b| {
        b.iter(|| {
            black_box(scheme.sign(black_box(&sk), black_box(&message.to_vec())));
        })
    });

    group.bench_function("verify", |b| {
        b.iter(|| {
            let valid = scheme.verify(
                black_box(&pk),
                black_box(&message.to_vec()),
                black_box(&signature),
            );
            debug_assert!(valid.is_ok());
            black_box(valid.is_ok());
        })
    });

    group.finish();
}

criterion_group!(benches, bench_ufos_operations);
criterion_main!(benches);
