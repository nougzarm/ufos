//! # General Finite Fields Operations
//!
//! This module provides the [`Fq`] structure, which allows for operations on finite fields
//! by implementing the [`FiniteField`] trait.

use core::ops::{Add, Mul, MulAssign, Sub};
use rand::Rng;
use std::{
    marker::PhantomData,
    ops::{AddAssign, Neg, SubAssign},
};

use crate::field::{
    prime_field::Fp,
    traits::{ExtensionConfig, FiniteField},
};

/// Finite field (As extension of prime field)
///
/// Implements the finite field $\mathbb{F}_q$ containing $q = p^e$ elements, where $p$ is a prime number.
/// Such a finite field can be described as an extension of prime finite field.
///
/// # Type Parameters
///
/// * `P` - Prime field characteristic ($\mathbb{F}_p$).
/// * `E` - Extension degree ($\mathbb{F}_{p^e} = \mathbb{F}_q$).
/// * `C` - Field extension parameters.
///
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Fq<const P: u8, const E: usize, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    pub coeffs: [C::Field; E],
    _config: PhantomData<C>,
}

impl<const P: u8, const E: usize, C> Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    /// Creates a new extension field element from its canonical basis coefficients.
    ///
    /// # Arguments
    ///
    /// * `coeffs` - Array of $e$ coefficients in $\mathbb{F}_p$ in ascending degree order $(c_0, \dots, c_{e-1})$.
    pub const fn new(coeffs: [Fp<P>; E]) -> Self {
        Self {
            coeffs,
            _config: PhantomData,
        }
    }

    /// Returns the additive identity $0 \in \mathbb{F}_q$.
    pub fn zero() -> Self {
        Self::new([<Fp<P> as FiniteField>::zero(); E])
    }

    pub fn into_fp(&self) -> Option<Fp<P>> {
        for i in 1..E {
            if !self.coeffs[i].is_zero() {
                return None;
            }
        }
        Some(self.coeffs[0])
    }

    /// Returns the canonical generator $\xi$ of the extension.
    ///
    /// Represented as the polynomial $0 + 1 \cdot \xi^1 + 0 \cdot \xi^2 + \dots + 0 \cdot \xi^{e-1}$.
    pub fn generator() -> Self {
        let mut xi = Self::zero();
        xi.coeffs[1] = Fp::<P>::one();
        xi
    }

    /// Returns the canonical basis $(1, \xi, \xi^2, \dots, \xi^{e-1})$ of $\mathbb{F}_q$ over $\mathbb{F}_p$.
    ///
    /// The $i$-th element of the returned array has coefficient $1$ at index $i$ and $0$ elsewhere.
    pub fn base() -> [Self; E] {
        let res: [Self; E] = core::array::from_fn(|i| {
            let mut coeffs = [Fp::<P>::zero(); E];
            coeffs[i] = Fp::<P>::one();
            Self::new(coeffs)
        });
        res
    }

    /// Computes the $p$-th power of the canonical generator $\xi$.
    ///
    /// Used as the primary building block for Horner-based evaluation of the Frobenius endomorphism.
    pub fn xi_pow_p() -> Self {
        let xi = Self::generator();
        xi.pow(P as u64)
    }

    /// Evaluates the Frobenius automorphism $\phi(\alpha) = \alpha^p$.
    ///
    /// Exploits the $\mathbb{F}_p$-linearity of the Frobenius map (since $c_j^p = c_j$ for all $c_j \in \mathbb{F}_p$):
    ///
    /// $$\phi\left(\sum_{j=0}^{e-1} c_j \xi^j\right) = \sum_{j=0}^{e-1} c_j (\xi^p)^j$$
    ///
    /// Evaluated efficiently using Horner's rule with $\xi^p$.
    pub fn frobenius(&self) -> Self {
        let xi_p = Self::xi_pow_p();
        let mut res = Self::zero();

        for i in (0..E).rev() {
            if i == E - 1 {
                res = Self::from(self.coeffs[i]);
            } else {
                res = res * xi_p + Self::from(self.coeffs[i]);
            }
        }
        res
    }

    /// Computes the iterated Frobenius power $\phi^a(\alpha) = \alpha^{p^a}$.
    ///
    /// Since the Galois group $\mathrm{Gal}(\mathbb{F}_{p^e}/\mathbb{F}_p)$ is cyclic of order $e$,
    /// the exponent $a$ is automatically reduced modulo $e$:
    ///
    /// $$\alpha^{[a]} = \alpha^{p^{a \pmod e}}$$
    ///
    /// # Arguments
    ///
    /// * `a` - Frobenius exponent.
    pub fn frobenius_pow(&self, a: usize) -> Self {
        let shift = a % E;
        if shift == 0 {
            return *self;
        }

        let matrix = &C::frobenius_table()[shift];
        let mut acc = [0u32; E];

        for (j, matrix_row) in matrix.iter().enumerate().take(E) {
            let x_j = self.coeffs[j].value() as u32;
            if x_j != 0 {
                for k in 0..E {
                    acc[k] += x_j * (matrix_row[k].value() as u32);
                }
            }
        }

        let p_u32 = P as u32;
        let coeffs = core::array::from_fn(|k| Fp::from((acc[k] % p_u32) as u8));
        Self::new(coeffs)
    }

    /// Computes the multiplicative inverse $\alpha^{-1}$ in $\mathbb{F}_{p^e}$ using the Itoh-Tsujii algorithm.
    ///
    /// # Panics
    ///
    /// Panics if $\alpha = 0$.
    pub fn itoh_tsujii_inv(&self) -> Self {
        assert!(*self != Self::zero());

        let m = E - 1;
        let total_bits = (usize::BITS - m.leading_zeros()) as usize;
        let mut acc = *self;
        let mut current_len = 1;

        for i in (0..total_bits - 1).rev() {
            acc = acc * acc.frobenius_pow(current_len);
            current_len *= 2;

            if (m & (1 << i)) != 0 {
                acc *= self.frobenius_pow(current_len);
                current_len += 1;
            }
        }
        debug_assert_eq!(current_len, m);

        let beta = acc.frobenius_pow(1);

        let norm = (*self * beta).into_fp().unwrap();
        let inv_norm = norm.inv();

        let mut res = beta;
        for c in res.coeffs.iter_mut() {
            *c *= inv_norm;
        }

        res
    }
}

impl<const P: u8, const E: usize, C> Default for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    fn default() -> Self {
        Self::zero()
    }
}

impl<const P: u8, const E: usize, C> From<Fp<P>> for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    /// Embeds a base field element $c \in \mathbb{F}_p$ into the extension field $\mathbb{F}_q$ as $c \cdot \xi^0$.
    fn from(value: Fp<P>) -> Self {
        let mut result = Self::zero();
        result.coeffs[0] = value;
        result
    }
}

impl<const P: u8, const E: usize, C> Add for &Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Fq<P, E, C>;

    /// Computes component-wise addition in $\mathbb{F}_{p^e}$.
    fn add(self, rhs: Self) -> Self::Output {
        Fq::<P, E, C>::new(core::array::from_fn(|i| self.coeffs[i] + rhs.coeffs[i]))
    }
}

impl<const P: u8, const E: usize, C> Add for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        Add::add(&self, &rhs)
    }
}

impl<const P: u8, const E: usize, C> AddAssign for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    fn add_assign(&mut self, rhs: Self) {
        for (i, item) in self.coeffs.iter_mut().enumerate() {
            *item += rhs.coeffs[i];
        }
    }
}

impl<const P: u8, const E: usize, C> Neg for &Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Fq<P, E, C>;

    /// Computes the additive inverse by negating each coefficient in $\mathbb{F}_p$.
    fn neg(self) -> Self::Output {
        Fq::<P, E, C>::new(core::array::from_fn(|i| -&self.coeffs[i]))
    }
}

impl<const P: u8, const E: usize, C> Neg for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Self;

    fn neg(self) -> Self::Output {
        -&self
    }
}

impl<const P: u8, const E: usize, C> Sub for &Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Fq<P, E, C>;

    /// Computes component-wise subtraction in $\mathbb{F}_{p^e}$.
    fn sub(self, rhs: Self) -> Self::Output {
        Fq::<P, E, C>::new(core::array::from_fn(|i| self.coeffs[i] - rhs.coeffs[i]))
    }
}

impl<const P: u8, const E: usize, C> Sub for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        Sub::sub(&self, &rhs)
    }
}

impl<const P: u8, const E: usize, C> SubAssign for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    fn sub_assign(&mut self, rhs: Self) {
        for (i, item) in self.coeffs.iter_mut().enumerate() {
            *item -= rhs.coeffs[i];
        }
    }
}

impl<const P: u8, const E: usize, C> Mul for &Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Fq<P, E, C>;

    /// Multiplies two extension field elements modulo the irreducible polynomial $i(\xi)$.
    ///
    /// Computes the unreduced polynomial product of degree at most $2e - 2$, split into
    /// low-degree (`low`) and high-degree (`high`) parts, followed by iterative reduction
    /// using `C::REDUCE_COEFFS`.
    fn mul(self, rhs: Self) -> Self::Output {
        let mut low = [0u32; E];
        let mut high = [0u32; E];

        for i in 0..E {
            let a_i = self.coeffs[i].value() as u32;
            if a_i == 0 {
                continue;
            }
            let split = E - i;

            for j in 0..split {
                low[i + j] += a_i * (rhs.coeffs[j].value() as u32);
            }
            for j in split..E {
                high[i + j - E] += a_i * (rhs.coeffs[j].value() as u32);
            }
        }

        let p_u32 = P as u32;
        for d in (0..E - 1).rev() {
            let c = high[d] % p_u32;
            if c == 0 {
                continue;
            }
            let split = E - d;

            for j in 0..split {
                low[d + j] += c * (C::REDUCE_COEFFS[j].value() as u32);
            }
            for j in split..E {
                high[d + j - E] += c * (C::REDUCE_COEFFS[j].value() as u32);
            }
        }

        let coeffs = core::array::from_fn(|k| Fp::from_canonical((low[k] % p_u32) as u8));
        Fq::<P, E, C>::new(coeffs)
    }
}

impl<const P: u8, const E: usize, C> Mul for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    type Output = Self;

    fn mul(self, rhs: Self) -> Self::Output {
        Mul::mul(&self, &rhs)
    }
}

impl<const P: u8, const E: usize, C> MulAssign for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<const P: u8, const E: usize, C> FiniteField for Fq<P, E, C>
where
    C: ExtensionConfig<E, Field = Fp<P>>,
{
    /// Returns the additive identity $0 \in \mathbb{F}_q$.
    fn zero() -> Self {
        Self::zero()
    }

    /// Returns the multiplicative identity $1 \in \mathbb{F}_q$.
    fn one() -> Self {
        Self::from(<Fp<P> as FiniteField>::one())
    }

    fn is_zero(&self) -> bool {
        for i in 0..E {
            if !self.coeffs[i].is_zero() {
                return false;
            };
        }
        true
    }

    /// Generates a uniformly random field element by sampling $e$ random coordinates in $\mathbb{F}_p$.
    ///
    /// # Arguments
    ///
    /// * `rng` - Pseudo-random generator reference.
    fn random<R: Rng + ?Sized>(rng: &mut R) -> Self {
        let coeffs: [Fp<P>; E] = core::array::from_fn(|_| Fp::random(rng));
        Self::new(coeffs)
    }

    /// Deterministically expands a byte seed into a sequence of extension field elements using `Shake256`.
    ///
    /// Expands `count * E` base field elements from `seed` and groups them into $e$-tuples.
    ///
    /// # Arguments
    ///
    /// * `seed` - The input entropy byte slice.
    /// * `count` - The number of [`Fq`] elements to generate.
    fn expand_from_seed(seed: &[u8], count: usize) -> Vec<Self> {
        let coeffs_list = <Fp<P> as FiniteField>::expand_from_seed(seed, count * E);
        let mut list = Vec::<Self>::with_capacity(count);

        for i in 0..count {
            let array: [Fp<P>; E] = core::array::from_fn(|j| coeffs_list[i * E + j]);
            list.push(Self::new(array));
        }

        list
    }

    fn inv(&self) -> Self {
        self.itoh_tsujii_inv()
    }
}

#[cfg(test)]
mod ufs_tests {
    use std::{assert_eq, println};

    use crate::params::F31_61;

    use super::*;

    const P: u8 = 61;
    type F = crate::params::F31_61;

    #[test]
    fn fq_field_laws() {
        for _ in 0..P {
            let a = F::random(&mut rand_core::OsRng);
            assert_eq!(a + F::zero(), a);
            assert_eq!(a * F::one(), a);
            assert_eq!(a + (-a), F::zero());

            for _ in 0..P {
                let b = F::random(&mut rand_core::OsRng);
                assert_eq!(a + b, b + a);
                assert_eq!(a * b, b * a);

                for _ in 0..P {
                    let c = F::random(&mut rand_core::OsRng);
                    assert_eq!(a * (b + c), a * b + a * c);
                }
            }
        }
    }

    #[test]
    fn test_itoh_tsujii_inversion() {
        let mut rng = rand::thread_rng();

        for _ in 0..100 {
            let a = F::random(&mut rng);
            if a != F::zero() {
                let a_inv = a.inv();
                assert_eq!(a * a_inv, F::one());
                assert_eq!(a_inv.inv(), a);
            }
        }
    }

    /* #[test]
    fn test_reducible_polynomial_detects_zero_divisors() {
        #[derive(Copy, Clone, Default, Debug, PartialEq, Eq)]
        struct ReducibleConfig;

        impl ExtensionConfig<61> for ReducibleConfig {
            type Field = Fp<31>;
            const REDUCE_COEFFS: [Fp<31>; 61] = {
                let mut coeffs = [Self::Field::new(0); 61];
                coeffs[0] = Fp::new(28);
                coeffs[1] = Fp::new(6);
                coeffs[2] = Fp::new(30);
                coeffs
            };

            #[allow(long_running_const_eval)]
            const FROBENIUS_TABLE: [[[Fp<31>; 61]; 61]; 61] =
                Fq::<31, 61, Self>::compute_frobenius_table();
        }

        type BadFq = Fq<31, 61, ReducibleConfig>;

        // a = x^3 + 23*x^2 + 15*x + 2
        let mut a_coeffs = [Fp::zero(); 61];
        a_coeffs[0] = Fp::from_canonical(2);
        a_coeffs[1] = Fp::from_canonical(15);
        a_coeffs[2] = Fp::from_canonical(23);
        a_coeffs[3] = Fp::from_canonical(1);
        let a = BadFq::new(a_coeffs);

        let b_coeffs: [Fp<31>; 61] = [
            17, 9, 1, 20, 20, 7, 2, 3, 13, 22, 25, 18, 16, 17, 5, 7, 21, 23, 1, 12, 11, 27, 6, 11,
            21, 23, 30, 27, 30, 23, 27, 14, 7, 21, 3, 27, 16, 2, 20, 5, 26, 1, 1, 30, 11, 6, 15,
            30, 18, 24, 1, 2, 8, 25, 14, 22, 18, 8, 1, 0, 0,
        ]
        .map(Into::into);
        let b = BadFq::new(b_coeffs);

        assert_ne!(a, BadFq::zero());
        assert_ne!(b, BadFq::zero());

        let prod = a * b;

        assert_eq!(prod, BadFq::zero());
    } */
}
