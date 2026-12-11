//! The ABI borrows caller-owned buffers for one call. No allocation crosses the boundary.
mod complex;
use std::{mem, slice};

#[cfg(panic = "abort")]
compile_error!("The OAT bridge requires panic unwinding");

#[no_mangle]
pub extern "C" fn simplicial_oat_abi_version() -> u32 {
    1
}

fn length(n: u64) -> Result<usize, &'static str> {
    if n > (isize::MAX as usize / mem::size_of::<i64>()) as u64 {
        Err("buffer too large")
    } else {
        Ok(n as usize)
    }
}

unsafe fn input<'a>(p: *const i64, n: usize) -> Result<&'a [i64], &'static str> {
    if n == 0 {
        return Ok(&[]);
    }
    if p.is_null() || !p.is_aligned() {
        return Err("null or misaligned input buffer");
    }
    Ok(slice::from_raw_parts(p, n))
}

/// Dimensions and births have n elements, offsets n+1 and entries m. Entries
/// are zero-based cell IDs. The caller must provide valid non-overlapping
/// buffers of the declared sizes. On success output[n] holds -1 for cells
/// that did not give birth, 0 for essential births and a one-based death ID
/// otherwise. On failure error receives a NUL-terminated diagnostic if capacity permits.
///
/// # Safety
/// All nonempty buffers must remain accessible and immutable (except for the
/// writable output) for the duration of the call. A zero status means success.
#[no_mangle]
pub unsafe extern "C" fn simplicial_oat_pairs(
    n: u64,
    dimensions: *const i64,
    births: *const i64,
    offsets: *const i64,
    m: u64,
    entries: *const i64,
    maxdim: i64,
    output: *mut i64,
    error: *mut u8,
    error_capacity: u64,
) -> i32 {
    write_pairs(n, output, error, error_capacity, |n| {
        let m = length(m)?;
        complex::persistence(
            input(dimensions, n)?,
            input(births, n)?,
            input(offsets, n + 1)?,
            input(entries, m)?,
            maxdim,
        )
    })
}

/// Compute persistence from signed integer coefficients parallel to the boundary entries.
/// Modulus zero selects exact rational arithmetic. A prime modulus selects that finite field.
///
/// # Safety
/// The buffers must satisfy the requirements of `simplicial_oat_pairs`. The coefficients
/// buffer has the same length as entries and is also immutable during the call.
#[no_mangle]
pub unsafe extern "C" fn simplicial_oat_pairs_field_v1(
    n: u64,
    dimensions: *const i64,
    births: *const i64,
    offsets: *const i64,
    m: u64,
    entries: *const i64,
    coefficients: *const i64,
    modulus: u64,
    maxdim: i64,
    output: *mut i64,
    error: *mut u8,
    error_capacity: u64,
) -> i32 {
    write_pairs(n, output, error, error_capacity, |n| {
        let m = length(m)?;
        complex::persistence_in_field(
            input(dimensions, n)?,
            input(births, n)?,
            input(offsets, n + 1)?,
            input(entries, m)?,
            input(coefficients, m)?,
            modulus,
            maxdim,
        )
    })
}

unsafe fn write_pairs(
    n: u64,
    output: *mut i64,
    error: *mut u8,
    error_capacity: u64,
    compute: impl FnOnce(usize) -> Result<Vec<i64>, &'static str> + std::panic::UnwindSafe,
) -> i32 {
    let result = std::panic::catch_unwind(|| {
        let n = length(n)?;
        length(n as u64 + 1)?;
        if n != 0 && (output.is_null() || !output.is_aligned()) {
            return Err("null or misaligned output buffer");
        }
        let result = compute(n)?;
        if n != 0 {
            std::ptr::copy_nonoverlapping(result.as_ptr(), output, n);
        }
        Ok(())
    });
    let (code, message) = match result {
        Ok(Ok(())) => return 0,
        Ok(Err(message)) => (1, message),
        Err(_) => (2, "OAT panicked during reduction"),
    };
    if !error.is_null() && error_capacity > 0 {
        let count = message.len().min((error_capacity - 1) as usize);
        std::ptr::copy_nonoverlapping(message.as_ptr(), error, count);
        *error.add(count) = 0;
    }
    code
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CStr;

    fn pairs(d: &[i64], t: &[i64], o: &[i64], e: &[i64]) -> Result<Vec<i64>, String> {
        let mut output = vec![-9; d.len()];
        let mut error = [0; 100];
        let code = unsafe {
            simplicial_oat_pairs(
                d.len() as u64,
                d.as_ptr(),
                t.as_ptr(),
                o.as_ptr(),
                e.len() as u64,
                e.as_ptr(),
                4,
                output.as_mut_ptr(),
                error.as_mut_ptr(),
                100,
            )
        };
        if code == 0 {
            Ok(output)
        } else {
            Err(unsafe { CStr::from_ptr(error.as_ptr().cast()) }
                .to_str()
                .unwrap()
                .into())
        }
    }

    #[test]
    fn cycle_and_filling() {
        // Two directed edges of opposite orientation form a circle; a 2-cell fills it.
        let d = [0, 0, 1, 1, 2];
        let t = [0, 0, 1, 3, 6];
        let o = [0, 0, 0, 2, 4, 6];
        let e = [0, 1, 0, 1, 2, 3];
        assert_eq!(pairs(&d, &t, &o, &e).unwrap(), [0, 3, -1, 5, -1]);
    }

    #[test]
    fn invalid_chain_then_valid_call() {
        assert!(pairs(&[0, 1, 2], &[1, 2, 3], &[0, 0, 1, 2], &[0, 1])
            .unwrap_err()
            .contains("squared"));
        assert!(pairs(&[0, 1], &[1, 1], &[0, 0, 1], &[1])
            .unwrap_err()
            .contains("precede"));
        assert!(pairs(&[0, 2], &[1, 2], &[0, 0, 1], &[0])
            .unwrap_err()
            .contains("dimension"));
        assert!(pairs(&[0, 0], &[2, 1], &[0, 0, 0], &[])
            .unwrap_err()
            .contains("filtration"));
        assert!(pairs(&[0], &[1], &[1, 0], &[])
            .unwrap_err()
            .contains("offsets"));
        assert_eq!(
            pairs(&[0, 1], &[1, 2], &[0, 0, 2], &[0, 0]).unwrap(),
            [0, 0]
        );
        assert_eq!(pairs(&[0, 4], &[1, 2], &[0, 0, 0], &[]).unwrap(), [0, 0]);
    }

    #[test]
    fn empty_null_and_oversized_buffers() {
        use std::ptr::{null, null_mut};
        assert_eq!(simplicial_oat_abi_version(), 1);
        unsafe {
            assert_eq!(
                simplicial_oat_pairs(
                    0,
                    null(),
                    null(),
                    &0,
                    0,
                    null(),
                    0,
                    null_mut(),
                    null_mut(),
                    0
                ),
                0
            );
            for n in [1, u64::MAX] {
                assert_eq!(
                    simplicial_oat_pairs(
                        n,
                        null(),
                        null(),
                        null(),
                        0,
                        null(),
                        0,
                        null_mut(),
                        null_mut(),
                        0
                    ),
                    1
                );
            }
        }
    }
}
