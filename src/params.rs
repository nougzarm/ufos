use crate::field::{
    extension::Fq,
    prime_field::Fp,
    traits::{ExtensionConfig, FiniteField},
};
use crate::scheme::traits::UfoParameters;
use std::sync::LazyLock;

/// Level I of UFOs : P = 31, E = 61
#[derive(Copy, Clone, Default, PartialEq, Debug)]
pub struct Level1Config;

static FROBENIUS_TABLE_31_61: LazyLock<[[[Fp<31>; 61]; 61]; 61]> = LazyLock::new(|| {
    let mut table = [[[Fp::zero(); 61]; 61]; 61];

    let mut basis = Fq::<31, 61, Level1Config>::base();

    for a in 0..61 {
        for j in 0..61 {
            table[a][j] = basis[j].coeffs;
        }

        if a + 1 < 61 {
            for j in 0..61 {
                basis[j] = basis[j].frobenius();
            }
        }
    }

    table
});

impl ExtensionConfig<61> for Level1Config {
    type Field = Fp<31>;

    const REDUCE_COEFFS: [Self::Field; 61] = {
        let mut coeffs = [Self::Field::new(0); 61];
        coeffs[0] = Fp::from_canonical(3);
        coeffs[1] = Fp::from_canonical(25);
        coeffs[2] = Fp::from_canonical(1);
        coeffs
    };

    #[inline]
    fn frobenius_table() -> &'static [[[Fp<31>; 61]; 61]; 61] {
        &FROBENIUS_TABLE_31_61
    }
}

impl UfoParameters<5, 1> for Level1Config {
    const A_SCHEDULE: [[usize; 5]; 1] = [[0, 7, 13, 15, 35]];
    const B_SCHEDULE: [[usize; 5]; 1] = [[9, 54, 29, 37, 47]];
}

/// Level III of UFOs : P = 61, E = 89
#[derive(Copy, Clone, Default, PartialEq, Debug)]
pub struct Level3Config;

static FROBENIUS_TABLE_61_89: LazyLock<[[[Fp<61>; 89]; 89]; 89]> = LazyLock::new(|| {
    let mut table = [[[Fp::zero(); 89]; 89]; 89];

    let mut basis = Fq::<61, 89, Level3Config>::base();

    for a in 0..89 {
        for j in 0..89 {
            table[a][j] = basis[j].coeffs;
        }

        if a + 1 < 89 {
            for j in 0..89 {
                basis[j] = basis[j].frobenius();
            }
        }
    }

    table
});

impl ExtensionConfig<89> for Level3Config {
    type Field = Fp<61>;

    const REDUCE_COEFFS: [Self::Field; 89] = {
        let mut coeffs = [Self::Field::new(0); 89];
        coeffs[0] = Fp::from_canonical(2);
        coeffs[1] = Fp::from_canonical(30);
        coeffs
    };

    #[inline]
    fn frobenius_table() -> &'static [[[Fp<61>; 89]; 89]; 89] {
        &FROBENIUS_TABLE_61_89
    }
}

impl UfoParameters<5, 1> for Level3Config {
    const A_SCHEDULE: [[usize; 5]; 1] = [[0, 28, 40, 52, 53]];
    const B_SCHEDULE: [[usize; 5]; 1] = [[13, 43, 61, 84, 76]];
}

/// Level V of UFOs : P = 61, E = 127
#[derive(Copy, Clone, Default, PartialEq, Debug)]
pub struct Level5Config;

static FROBENIUS_TABLE_61_127: LazyLock<[[[Fp<61>; 127]; 127]; 127]> = LazyLock::new(|| {
    let mut table = [[[Fp::zero(); 127]; 127]; 127];

    let mut basis = Fq::<61, 127, Level5Config>::base();

    for a in 0..127 {
        for j in 0..127 {
            table[a][j] = basis[j].coeffs;
        }

        if a + 1 < 127 {
            for j in 0..127 {
                basis[j] = basis[j].frobenius();
            }
        }
    }

    table
});

impl ExtensionConfig<127> for Level5Config {
    type Field = Fp<61>;

    const REDUCE_COEFFS: [Self::Field; 127] = {
        let mut coeffs = [Self::Field::new(0); 127];
        coeffs[0] = Fp::from_canonical(46);
        coeffs[6] = Fp::from_canonical(60);
        coeffs
    };

    #[inline]
    fn frobenius_table() -> &'static [[[Fp<61>; 127]; 127]; 127] {
        &FROBENIUS_TABLE_61_127
    }
}

impl UfoParameters<5, 1> for Level5Config {
    const A_SCHEDULE: [[usize; 5]; 1] = [[0, 22, 29, 53, 94]];
    const B_SCHEDULE: [[usize; 5]; 1] = [[2, 83, 74, 79, 111]];
}

pub type F31_61 = crate::field::extension::Fq<31, 61, Level1Config>;
pub type F61_89 = crate::field::extension::Fq<61, 89, Level3Config>;
pub type F61_127 = crate::field::extension::Fq<61, 127, Level5Config>;
