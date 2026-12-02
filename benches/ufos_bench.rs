use criterion::{black_box, criterion_group, criterion_main, Criterion};
use ufos::scheme::traits::SignatureScheme;
use ufos::{UfosLevel1, UfosLevel3, UfosLevel5};

fn bench_level<S>(c: &mut Criterion, group_name: &str, scheme: S)
where
    S: SignatureScheme<Message = Vec<u8>>,
{
    let mut group = c.benchmark_group(group_name);
    group.sample_size(30);

    let msg = b"Benchmark message for UFOs post-quantum signature scheme".to_vec();
    let (sk, pk) = scheme.keygen();
    let sig = scheme.sign(&sk, &msg);

    group.bench_function("keygen", |b| {
        b.iter(|| black_box(scheme.keygen()));
    });

    group.bench_function("sign", |b| {
        b.iter(|| black_box(scheme.sign(black_box(&sk), black_box(&msg))));
    });

    group.bench_function("verify", |b| {
        b.iter(|| black_box(scheme.verify(black_box(&pk), black_box(&msg), black_box(&sig))));
    });

    group.finish();
}

fn ufos_benchmarks(c: &mut Criterion) {
    bench_level(c, "UFOs_Level1", UfosLevel1::new());
    bench_level(c, "UFOs_Level3", UfosLevel3::new());
    bench_level(c, "UFOs_Level5", UfosLevel5::new());
}

criterion_group!(benches, ufos_benchmarks);
criterion_main!(benches);
