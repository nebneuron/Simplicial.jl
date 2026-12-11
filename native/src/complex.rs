use num::rational::BigRational;
use oat_rust::algebra::chain_complexes::{ChainComplex, FilteredChainComplex};
use oat_rust::algebra::matrices::operations::umatch::differential::DifferentialUmatch;
use oat_rust::algebra::matrices::query::{MatrixAlgebra, MatrixOracle};
use oat_rust::algebra::rings::traits::DivisionRingOperations;
use oat_rust::algebra::rings::types::field_prime_order::{BooleanField, PrimeOrderField};
use oat_rust::algebra::rings::types::native::RingOperatorForNativeRustNumberType;
use oat_rust::utilities::order::{OrderOperatorAuto, OrderOperatorByKey};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Debug;

type Entry<C> = (usize, C);
type Entries<'a, C> = std::iter::Cloned<std::slice::Iter<'a, Entry<C>>>;

struct BoundaryMatrix<'a, R: DivisionRingOperations> {
    dimensions: &'a [i64],
    births: &'a [i64],
    basis: BTreeMap<i64, Vec<usize>>,
    rows: Vec<Vec<Entry<R::Element>>>,
    columns: Vec<Vec<Entry<R::Element>>>,
    ring: R,
}

impl<'a, R> MatrixOracle for &'a BoundaryMatrix<'_, R>
where
    R: DivisionRingOperations,
    R::Element: Clone,
{
    type Coefficient = R::Element;
    type RowIndex = usize;
    type ColumnIndex = usize;
    type RowEntry = Entry<R::Element>;
    type ColumnEntry = Entry<R::Element>;
    type Row = Entries<'a, R::Element>;
    type Column = Entries<'a, R::Element>;
    type RowReverse = std::iter::Rev<Self::Row>;
    type ColumnReverse = std::iter::Rev<Self::Column>;

    fn row(&self, i: &usize) -> Self::Row {
        self.rows[*i].iter().cloned()
    }
    fn column(&self, i: &usize) -> Self::Column {
        self.columns[*i].iter().cloned()
    }
    fn row_reverse(&self, i: &usize) -> Self::RowReverse {
        self.row(i).rev()
    }
    fn column_reverse(&self, i: &usize) -> Self::ColumnReverse {
        self.column(i).rev()
    }
    fn has_row_for_index(&self, i: &usize) -> bool {
        *i < self.rows.len()
    }
    fn has_column_for_index(&self, i: &usize) -> bool {
        *i < self.columns.len()
    }
    fn structural_nonzero_entry(&self, r: &usize, c: &usize) -> Option<R::Element> {
        let column = self.columns.get(*c)?;
        let i = column.binary_search_by_key(r, |entry| entry.0).ok()?;
        Some(column[i].1.clone())
    }
}

impl<R> oat_rust::algebra::matrices::operations::MatrixOracleOperations for &BoundaryMatrix<'_, R>
where
    R: DivisionRingOperations + Clone,
    R::Element: Clone,
{
}

impl<R> MatrixAlgebra for &BoundaryMatrix<'_, R>
where
    R: DivisionRingOperations + Clone,
    R::Element: Clone,
{
    type RingOperator = R;
    type OrderOperatorForRowEntries = OrderOperatorByKey;
    type OrderOperatorForColumnEntries = OrderOperatorByKey;
    type OrderOperatorForRowIndices = OrderOperatorAuto;
    type OrderOperatorForColumnIndices = OrderOperatorAuto;

    fn ring_operator(&self) -> R {
        self.ring.clone()
    }
    fn order_operator_for_row_entries(&self) -> OrderOperatorByKey {
        OrderOperatorByKey::new()
    }
    fn order_operator_for_column_entries(&self) -> OrderOperatorByKey {
        OrderOperatorByKey::new()
    }
    fn order_operator_for_row_indices(&self) -> OrderOperatorAuto {
        OrderOperatorAuto::new()
    }
    fn order_operator_for_column_indices(&self) -> OrderOperatorAuto {
        OrderOperatorAuto::new()
    }
}

impl<'a, R> ChainComplex for &'a BoundaryMatrix<'_, R>
where
    R: DivisionRingOperations + Clone,
    R::Element: Clone,
{
    type BasisVectorIndicesIterable = std::iter::Copied<std::slice::Iter<'a, usize>>;
    fn basis_vector_indices_for_dimension(&self, d: isize) -> Self::BasisVectorIndicesIterable {
        self.basis
            .get(&(d as i64))
            .map(Vec::as_slice)
            .unwrap_or(&[])
            .iter()
            .copied()
    }
    fn dimension_for_basis_vector_with_index(&self, i: &usize) -> Result<isize, usize> {
        self.dimensions.get(*i).map(|d| *d as isize).ok_or(*i)
    }
}

impl<R> FilteredChainComplex for &BoundaryMatrix<'_, R>
where
    R: DivisionRingOperations + Clone,
    R::Element: Clone,
{
    type FiltrationValue = i64;
    fn filtration_value_for_basis_vector_with_index(&self, i: &usize) -> Result<i64, usize> {
        self.births.get(*i).copied().ok_or(*i)
    }
}

fn validate_filtration(
    dimensions: &[i64],
    births: &[i64],
    offsets: &[i64],
    entries: usize,
) -> Result<(), &'static str> {
    if offsets.len() != dimensions.len() + 1
        || offsets.first() != Some(&0)
        || offsets.last() != Some(&(entries as i64))
        || offsets.windows(2).any(|v| v[0] > v[1])
    {
        return Err("invalid boundary offsets");
    }
    if dimensions
        .iter()
        .any(|&d| d < 0 || d >= isize::MAX as i64 - 1)
    {
        return Err("cell dimension out of range");
    }
    if births.windows(2).any(|v| v[0] > v[1]) {
        return Err("cells must be ordered by increasing filtration value");
    }
    Ok(())
}

fn checked_row(dimensions: &[i64], col: usize, row: i64) -> Result<usize, &'static str> {
    let row = usize::try_from(row).map_err(|_| "negative boundary index")?;
    if row >= col {
        return Err("boundary cell must precede its coface");
    }
    if dimensions[row] + 1 != dimensions[col] {
        return Err("boundary has the wrong dimension");
    }
    Ok(row)
}

impl<'a, R> BoundaryMatrix<'a, R>
where
    R: DivisionRingOperations,
    R::Element: Clone,
{
    fn new(dimensions: &'a [i64], births: &'a [i64], ring: R) -> Self {
        let n = dimensions.len();
        Self {
            dimensions,
            births,
            basis: BTreeMap::new(),
            rows: vec![Vec::new(); n],
            columns: vec![Vec::new(); n],
            ring,
        }
    }
}

pub fn persistence(
    dimensions: &[i64],
    births: &[i64],
    offsets: &[i64],
    entries: &[i64],
    maxdim: i64,
) -> Result<Vec<i64>, &'static str> {
    validate_filtration(dimensions, births, offsets, entries.len())?;
    let mut matrix = BoundaryMatrix::new(dimensions, births, BooleanField);
    let mut square = HashSet::new();
    for col in 0..dimensions.len() {
        matrix.basis.entry(dimensions[col]).or_default().push(col);
        let mut boundary = entries[offsets[col] as usize..offsets[col + 1] as usize].to_vec();
        boundary.sort_unstable();
        for run in boundary.chunk_by(|a, b| a == b) {
            let row = checked_row(dimensions, col, run[0])?;
            if run.len() % 2 == 0 {
                continue;
            }
            matrix.rows[row].push((col, true));
            matrix.columns[col].push((row, true));
            for &(face, _) in &matrix.columns[row] {
                if !square.insert(face) {
                    square.remove(&face);
                }
            }
        }
        if !square.is_empty() {
            return Err("boundary squared is nonzero over F2");
        }
    }

    Ok(pairings(&matrix, maxdim))
}

pub fn persistence_in_field(
    dimensions: &[i64],
    births: &[i64],
    offsets: &[i64],
    entries: &[i64],
    coefficients: &[i64],
    modulus: u64,
    maxdim: i64,
) -> Result<Vec<i64>, &'static str> {
    validate_filtration(dimensions, births, offsets, entries.len())?;
    if coefficients.len() != entries.len() {
        return Err("boundary indices and coefficients differ in length");
    }
    if modulus == 0 {
        let ring = RingOperatorForNativeRustNumberType::<BigRational>::new();
        let mut matrix = BoundaryMatrix::new(dimensions, births, ring);
        fill_signed(&mut matrix, offsets, entries, coefficients, |c| {
            BigRational::from_integer(c.into())
        })?;
        return Ok(pairings(&matrix, maxdim));
    }
    if modulus > i32::MAX as u64 || !primes::is_prime(modulus) {
        return Err("field must be prime and at most 2^31 - 1");
    }
    if modulus == 2 {
        let mut matrix = BoundaryMatrix::new(dimensions, births, BooleanField);
        fill_signed(&mut matrix, offsets, entries, coefficients, |c| c % 2 != 0)?;
        return Ok(pairings(&matrix, maxdim));
    }
    let mut matrix =
        BoundaryMatrix::new(dimensions, births, PrimeOrderField::new(modulus as usize));
    fill_signed(&mut matrix, offsets, entries, coefficients, |c| {
        c.rem_euclid(modulus as i64) as usize
    })?;
    Ok(pairings(&matrix, maxdim))
}

fn fill_signed<R>(
    matrix: &mut BoundaryMatrix<'_, R>,
    offsets: &[i64],
    entries: &[i64],
    coefficients: &[i64],
    coefficient: impl Fn(i64) -> R::Element,
) -> Result<(), &'static str>
where
    R: DivisionRingOperations,
    R::Element: Clone,
{
    let mut boundary = Vec::new();
    let mut square = HashMap::new();
    let ring = &matrix.ring;
    for col in 0..matrix.dimensions.len() {
        matrix
            .basis
            .entry(matrix.dimensions[col])
            .or_default()
            .push(col);
        let range = offsets[col] as usize..offsets[col + 1] as usize;
        boundary.extend(
            entries[range.clone()]
                .iter()
                .copied()
                .zip(coefficients[range].iter().copied()),
        );
        boundary.sort_unstable_by_key(|entry| entry.0);
        for run in boundary.chunk_by(|a, b| a.0 == b.0) {
            let row = checked_row(matrix.dimensions, col, run[0].0)?;
            let value = run
                .iter()
                .fold(R::zero(), |sum, &(_, c)| ring.add(sum, coefficient(c)));
            if ring.is_0(value.clone()) {
                continue;
            }
            for (face, c) in &matrix.columns[row] {
                let sum = square.entry(*face).or_insert_with(R::zero);
                *sum = ring.add(sum.clone(), ring.multiply(c.clone(), value.clone()));
            }
            matrix.rows[row].push((col, value.clone()));
            matrix.columns[col].push((row, value));
        }
        if square.drain().any(|(_, sum)| !ring.is_0(sum)) {
            return Err("boundary squared is nonzero over the selected field");
        }
        boundary.clear();
    }
    Ok(())
}

fn pairings<R>(matrix: &BoundaryMatrix<'_, R>, maxdim: i64) -> Vec<i64>
where
    R: DivisionRingOperations + Clone,
    R::Element: Clone + Debug + PartialEq,
{
    let mut partners = vec![-1; matrix.dimensions.len()];
    // Skip gaps in the grading. Each consecutive block is an independent complex.
    let degrees: Vec<i64> = matrix.basis.range(..=maxdim).map(|(&d, _)| d).collect();
    for block in degrees.chunk_by(|a, b| *a + 1 == *b) {
        let factor =
            DifferentialUmatch::new(matrix, block[0] as isize, block[block.len() - 1] as isize);
        let pairs = factor.asymmetric_umatch().generalized_matching_matrix_ref();
        for birth in factor.indices_in_homologically_valid_dimensions() {
            if !pairs.has_a_match_for_column_index(&birth) {
                partners[birth] = pairs
                    .column_index_for_row_index(&birth)
                    .map_or(0, |death| death as i64 + 1);
            }
        }
    }
    partners
}

#[cfg(test)]
mod tests {
    use super::persistence_in_field;

    #[test]
    fn coefficient_field_changes_pairing() {
        let pairs = |modulus| {
            persistence_in_field(
                &[0, 1, 2],
                &[0, 0, 1],
                &[0, 0, 0, 2],
                &[1, 1],
                &[i64::MAX, -i64::MAX + 2],
                modulus,
                2,
            )
        };
        assert_eq!(pairs(2).unwrap(), [0, 0, 0]);
        assert_eq!(pairs(3).unwrap(), [0, 3, -1]);
        assert_eq!(pairs(0).unwrap(), [0, 3, -1]);
        assert!(pairs(4).unwrap_err().contains("prime"));
    }

    #[test]
    fn chain_validation_uses_the_selected_field() {
        let pairs = |modulus| {
            persistence_in_field(
                &[0, 1, 2],
                &[0, 1, 2],
                &[0, 0, 1, 2],
                &[0, 1],
                &[2, 1],
                modulus,
                2,
            )
        };
        assert!(pairs(2).is_ok());
        assert!(pairs(3).unwrap_err().contains("boundary squared"));
        assert!(pairs(0).unwrap_err().contains("boundary squared"));
    }
}
