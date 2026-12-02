use crate::field::{
    extension::Fq,
    prime_field::Fp,
    traits::{ExtensionConfig, FiniteField},
};
use crate::scheme::traits::UfoParameters;
use std::sync::LazyLock;

fn build_frobenius_table<const P: u8, const E: usize, C>() -> Box<[[[Fp<P>; E]; E]; E]>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    let mut flat = vec![[[Fp::zero(); E]; E]; E];
    let mut basis = Fq::<P, E, C>::base();

    for (a, plane) in flat.iter_mut().enumerate() {
        for j in 0..E {
            plane[j] = basis[j].coeffs;
        }
        if a + 1 < E {
            for b in &mut basis {
                *b = b.frobenius();
            }
        }
    }

    flat.into_boxed_slice()
        .try_into()
        .unwrap_or_else(|_| unreachable!())
}

macro_rules! define_ufo_level {
    (
        $(#[$meta:meta])*
        config: $config:ident,
        field_alias: $alias:ident,
        p: $p:expr,
        e: $e:expr,
        reduce: [ $( ($idx:expr, $val:expr) ),* $(,)? ],
        a_schedule: $a_sched:expr,
        b_schedule: $b_sched:expr $(,)?
    ) => {
        $(#[$meta])*
        #[derive(Copy, Clone, Default, PartialEq, Debug)]
        pub struct $config;

        impl ExtensionConfig<$e> for $config {
            type Field = Fp<$p>;

            const REDUCE_COEFFS: [Self::Field; $e] = {
                let mut coeffs = [Fp::from_canonical(0); $e];
                $(
                    coeffs[$idx] = Fp::from_canonical($val);
                )*
                coeffs
            };

            #[inline]
            fn frobenius_table() -> &'static [[[Fp<$p>; $e]; $e]; $e] {
                static TABLE: LazyLock<Box<[[[Fp<$p>; $e]; $e]; $e]>> =
                    LazyLock::new(build_frobenius_table::<$p, $e, $config>);
                &TABLE
            }
        }

        impl UfoParameters<5, 1> for $config {
            const A_SCHEDULE: [[usize; 5]; 1] = [$a_sched];
            const B_SCHEDULE: [[usize; 5]; 1] = [$b_sched];
        }

        pub type $alias = Fq<$p, $e, $config>;
    };
}

define_ufo_level! {
    /// Level I of UFOs : P = 31, E = 61
    config: Level1Config,
    field_alias: F31_61,
    p: 31,
    e: 61,
    reduce: [(0, 3), (1, 25), (2, 1)],
    a_schedule: [0, 7, 13, 15, 35],
    b_schedule: [9, 54, 29, 37, 47],
}

define_ufo_level! {
    /// Level III of UFOs : P = 61, E = 89
    config: Level3Config,
    field_alias: F61_89,
    p: 61,
    e: 89,
    reduce: [(0, 2), (1, 30)],
    a_schedule: [0, 28, 40, 52, 53],
    b_schedule: [13, 43, 61, 84, 76],
}

define_ufo_level! {
    /// Level V of UFOs : P = 61, E = 127
    config: Level5Config,
    field_alias: F61_127,
    p: 61,
    e: 127,
    reduce: [(0, 46), (6, 60)],
    a_schedule: [0, 22, 29, 53, 94],
    b_schedule: [2, 83, 74, 79, 111],
}
