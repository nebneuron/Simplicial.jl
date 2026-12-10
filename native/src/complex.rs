use oat_rust::algebra::chain_complexes::{ChainComplex, FilteredChainComplex};
use oat_rust::algebra::matrices::operations::umatch::differential::DifferentialUmatch;
use oat_rust::algebra::matrices::query::{MatrixAlgebra, MatrixOracle};
use oat_rust::algebra::rings::types::field_prime_order::BooleanField;
use oat_rust::utilities::order::{OrderOperatorAuto, OrderOperatorByKey};
use std::collections::{BTreeMap, HashSet};

type Entry = (usize, bool);
type Entries<'a> = std::iter::Copied<std::slice::Iter<'a, Entry>>;

struct BoundaryMatrix<'a> {
    dimensions: &'a [i64],
    births: &'a [i64],
    basis: BTreeMap<i64, Vec<usize>>,
    rows: Vec<Vec<Entry>>,
    columns: Vec<Vec<Entry>>,
}

impl<'a> MatrixOracle for &'a BoundaryMatrix<'_> {
    type Coefficient = bool;
    type RowIndex = usize;
    type ColumnIndex = usize;
    type RowEntry = Entry;
    type ColumnEntry = Entry;
    type Row = Entries<'a>;
    type Column = Entries<'a>;
    type RowReverse = std::iter::Rev<Self::Row>;
    type ColumnReverse = std::iter::Rev<Self::Column>;

    fn row(&self, i: &usize) -> Self::Row {
        self.rows[*i].iter().copied()
    }
    fn column(&self, i: &usize) -> Self::Column {
        self.columns[*i].iter().copied()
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
    fn structural_nonzero_entry(&self, r: &usize, c: &usize) -> Option<bool> {
        self.columns
            .get(*c)?
            .binary_search(&(*r, true))
            .ok()
            .map(|_| true)
    }
}

impl oat_rust::algebra::matrices::operations::MatrixOracleOperations for &BoundaryMatrix<'_> {}

impl MatrixAlgebra for &BoundaryMatrix<'_> {
    type RingOperator = BooleanField;
    type OrderOperatorForRowEntries = OrderOperatorByKey;
    type OrderOperatorForColumnEntries = OrderOperatorByKey;
    type OrderOperatorForRowIndices = OrderOperatorAuto;
    type OrderOperatorForColumnIndices = OrderOperatorAuto;

    fn ring_operator(&self) -> BooleanField {
        BooleanField::new()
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

impl<'a> ChainComplex for &'a BoundaryMatrix<'_> {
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

impl FilteredChainComplex for &BoundaryMatrix<'_> {
    type FiltrationValue = i64;
    fn filtration_value_for_basis_vector_with_index(&self, i: &usize) -> Result<i64, usize> {
        self.births.get(*i).copied().ok_or(*i)
    }
}

pub fn persistence(
    dimensions: &[i64],
    births: &[i64],
    offsets: &[i64],
    entries: &[i64],
    maxdim: i64,
) -> Result<Vec<i64>, &'static str> {
    let n = dimensions.len();
    if offsets.first() != Some(&0)
        || offsets.last() != Some(&(entries.len() as i64))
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
    let mut matrix = BoundaryMatrix {
        dimensions,
        births,
        basis: BTreeMap::new(),
        rows: vec![Vec::new(); n],
        columns: vec![Vec::new(); n],
    };
    let mut square = HashSet::new();
    for col in 0..n {
        matrix.basis.entry(dimensions[col]).or_default().push(col);
        let mut boundary = entries[offsets[col] as usize..offsets[col + 1] as usize].to_vec();
        boundary.sort_unstable();
        for run in boundary.chunk_by(|a, b| a == b) {
            let row = usize::try_from(run[0]).map_err(|_| "negative boundary index")?;
            if row >= col {
                return Err("boundary cell must precede its coface");
            }
            if dimensions[row] + 1 != dimensions[col] {
                return Err("boundary has the wrong dimension");
            }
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

    let mut partners = vec![-1; n];
    // Skip gaps in the grading. Each consecutive block is an independent complex.
    let degrees: Vec<i64> = matrix.basis.range(..=maxdim).map(|(&d, _)| d).collect();
    for block in degrees.chunk_by(|a, b| *a + 1 == *b) {
        let factor =
            DifferentialUmatch::new(&matrix, block[0] as isize, block[block.len() - 1] as isize);
        let pairs = factor.asymmetric_umatch().generalized_matching_matrix_ref();
        for birth in factor.indices_in_homologically_valid_dimensions() {
            if !pairs.has_a_match_for_column_index(&birth) {
                partners[birth] = pairs
                    .column_index_for_row_index(&birth)
                    .map_or(0, |death| death as i64 + 1);
            }
        }
    }
    Ok(partners)
}
