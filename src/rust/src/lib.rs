use extendr_api::error::Result as RResult;
use extendr_api::prelude::*;
use matrixmultiply::dgemm;

const EPS: f64 = 1.0e-12;

fn matrix_shape(geno: &RMatrix<f64>) -> RResult<(usize, usize)> {
    let dim = geno.dim();
    if dim.len() != 2 || dim[0] == 0 || dim[1] == 0 {
        return Err("geno must be a non-empty numeric matrix".into());
    }
    Ok((dim[0], dim[1]))
}

fn validate_genotypes(geno: &RMatrix<f64>) -> RResult<(usize, usize)> {
    let (n_samples, n_markers) = matrix_shape(geno)?;
    for &value in geno.data() {
        if value.is_nan() {
            continue;
        }
        if !value.is_finite() {
            return Err("genotypes must be finite, or NA/NaN for missing values".into());
        }
        if (value - value.round()).abs() > EPS || !(0.0..=2.0).contains(&value) {
            return Err("genotypes must be dosage values 0, 1, or 2".into());
        }
    }
    Ok((n_samples, n_markers))
}

fn validate_analysis_matrix(matrix: &RMatrix<f64>) -> RResult<(usize, usize)> {
    let shape = matrix_shape(matrix)?;
    for &value in matrix.data() {
        if !value.is_nan() && !value.is_finite() {
            return Err("analysis matrix values must be finite or NA/NaN".into());
        }
    }
    Ok(shape)
}

fn column_value(geno: &RMatrix<f64>, row: usize, marker: usize, n_samples: usize) -> f64 {
    geno.data()[row + marker * n_samples]
}

fn marker_frequencies(geno: &RMatrix<f64>) -> Vec<Option<f64>> {
    let (n_samples, n_markers) = (geno.dim()[0], geno.dim()[1]);
    (0..n_markers)
        .map(|marker| {
            let mut n_called = 0usize;
            let mut allele_sum = 0.0;
            for row in 0..n_samples {
                let value = column_value(geno, row, marker, n_samples);
                if value.is_finite() {
                    n_called += 1;
                    allele_sum += value;
                }
            }
            if n_called == 0 {
                None
            } else {
                Some(allele_sum / (2.0 * n_called as f64))
            }
        })
        .collect()
}

fn valid_marker_denominator(geno: &RMatrix<f64>, frequencies: &[Option<f64>]) -> (Vec<bool>, f64) {
    let n_samples = geno.dim()[0];
    let mut keep = vec![false; frequencies.len()];
    let mut denominator = 0.0;
    for (j, frequency) in frequencies.iter().enumerate() {
        if let Some(p) = frequency {
            let contribution = 2.0 * p * (1.0 - p);
            let mut observed_variation = 0.0;
            for row in 0..n_samples {
                let value = column_value(geno, row, j, n_samples);
                if value.is_finite() {
                    observed_variation += (value - 2.0 * p).powi(2);
                }
            }
            if contribution > EPS && contribution.is_finite() && observed_variation > EPS {
                keep[j] = true;
                denominator += contribution;
            }
        }
    }
    (keep, denominator)
}

fn missing_as_mean(value: f64, p: f64) -> f64 {
    if value.is_nan() {
        2.0 * p
    } else {
        value
    }
}

fn retained_markers(geno: &RMatrix<f64>) -> (Vec<(usize, f64)>, f64) {
    let frequencies = marker_frequencies(geno);
    let (keep, denominator) = valid_marker_denominator(geno, &frequencies);
    let markers = frequencies
        .into_iter()
        .enumerate()
        .filter_map(|(marker, frequency)| {
            if keep[marker] {
                Some((
                    marker,
                    frequency.expect("kept marker must have a frequency"),
                ))
            } else {
                None
            }
        })
        .collect();
    (markers, denominator)
}

/// Pack centered genotypes as samples x markers in row-major order. This is
/// the layout expected by the cache-blocked GEMM kernel below.
fn centered_row_major(geno: &RMatrix<f64>, markers: &[(usize, f64)]) -> Vec<f64> {
    let n_samples = geno.dim()[0];
    let n_markers = markers.len();
    let mut centered = vec![0.0; n_samples * n_markers];
    for row in 0..n_samples {
        let output = &mut centered[row * n_markers..(row + 1) * n_markers];
        for (slot, &(marker, p)) in markers.iter().enumerate() {
            output[slot] = missing_as_mean(column_value(geno, row, marker, n_samples), p) - 2.0 * p;
        }
    }
    centered
}

/// Compute left %*% t(right), returning an R-compatible column-major matrix.
fn cross_product(
    left: &[f64],
    n_left: usize,
    right: &[f64],
    n_right: usize,
    n_markers: usize,
) -> Vec<f64> {
    let mut result = vec![0.0; n_left * n_right];
    // SAFETY: the buffers contain n_* x n_markers f64 values in row-major
    // order. The strides describe those layouts, and result has unique
    // column-major elements for every output coordinate.
    unsafe {
        dgemm(
            n_left,
            n_markers,
            n_right,
            1.0,
            left.as_ptr(),
            n_markers as isize,
            1,
            right.as_ptr(),
            1,
            n_markers as isize,
            0.0,
            result.as_mut_ptr(),
            1,
            n_left as isize,
        );
    }
    result
}

fn numeric_matrix(values: Vec<f64>, nrow: usize, ncol: usize) -> RMatrix<f64> {
    RMatrix::new_matrix(nrow, ncol, |row, col| values[row + col * nrow])
}

fn na_real_vector(length: usize) -> Vec<Option<f64>> {
    vec![None; length]
}

/// Compute per-marker quality-control statistics.
/// @param geno Numeric sample-by-marker genotype matrix.
/// @return A data frame of per-marker quality-control statistics.
#[extendr]
fn marker_qc_rust(geno: RMatrix<f64>) -> RResult<Robj> {
    let (n_samples, n_markers) = validate_genotypes(&geno)?;
    let mut n_called = Vec::with_capacity(n_markers);
    let mut call_rate = Vec::with_capacity(n_markers);
    let mut allele_frequency = Vec::with_capacity(n_markers);
    let mut maf = Vec::with_capacity(n_markers);
    let mut heterozygosity = Vec::with_capacity(n_markers);

    for marker in 0..n_markers {
        let mut called = 0usize;
        let mut allele_sum = 0.0;
        let mut heterozygotes = 0usize;
        for row in 0..n_samples {
            let value = column_value(&geno, row, marker, n_samples);
            if value.is_finite() {
                called += 1;
                allele_sum += value;
                if (value - 1.0).abs() <= EPS {
                    heterozygotes += 1;
                }
            }
        }

        n_called.push(called as i32);
        if called == 0 {
            call_rate.push(0.0);
            allele_frequency.push(None);
            maf.push(None);
            heterozygosity.push(None);
        } else {
            let p = allele_sum / (2.0 * called as f64);
            allele_frequency.push(Some(p));
            maf.push(Some(p.min(1.0 - p)));
            call_rate.push(called as f64 / n_samples as f64);
            heterozygosity.push(Some(heterozygotes as f64 / called as f64));
        }
    }

    Ok(data_frame!(
        n_called = n_called,
        call_rate = call_rate,
        allele_frequency = allele_frequency,
        maf = maf,
        heterozygosity = heterozygosity
    ))
}

/// Compute a VanRaden genomic relationship matrix with mean imputation.
/// @param geno Numeric sample-by-marker genotype matrix.
/// @return A sample-by-sample genomic relationship matrix.
#[extendr]
fn vanraden_grm_rust(geno: RMatrix<f64>) -> RResult<RMatrix<f64>> {
    let (n_samples, _) = validate_genotypes(&geno)?;
    let (markers, denominator) = retained_markers(&geno);
    if denominator <= EPS || !denominator.is_finite() {
        return Err("no polymorphic markers are available for the VanRaden GRM".into());
    }

    let centered = centered_row_major(&geno, &markers);
    let mut grm = cross_product(&centered, n_samples, &centered, n_samples, markers.len());
    for value in &mut grm {
        *value /= denominator;
    }
    Ok(numeric_matrix(grm, n_samples, n_samples))
}

/// Fit an intercept plus one dosage marker for every marker.
/// @param geno Numeric sample-by-marker analysis matrix.
/// @param phenotype Numeric phenotype vector.
/// @return A data frame of marker regression statistics.
#[extendr]
fn gwas_linear_rust(geno: RMatrix<f64>, phenotype: Vec<Rfloat>) -> RResult<Robj> {
    let (n_samples, n_markers) = validate_analysis_matrix(&geno)?;
    if phenotype.len() != n_samples {
        return Err("phenotype must have one value per genotype sample".into());
    }
    let phenotype: Vec<f64> = phenotype.into_iter().map(|value| value.0).collect();

    let mut beta = na_real_vector(n_markers);
    let mut standard_error = na_real_vector(n_markers);
    let mut statistic = na_real_vector(n_markers);
    let mut n = Vec::with_capacity(n_markers);
    let mut df: Vec<Option<i32>> = Vec::with_capacity(n_markers);

    for marker in 0..n_markers {
        let mut x = Vec::new();
        let mut y = Vec::new();
        for row in 0..n_samples {
            let genotype = column_value(&geno, row, marker, n_samples);
            let trait_value = phenotype[row];
            if genotype.is_finite() && trait_value.is_finite() {
                x.push(genotype);
                y.push(trait_value);
            }
        }

        let observed = x.len();
        n.push(observed as i32);
        if observed < 2 {
            df.push(NA_INTEGER);
            continue;
        }
        let residual_df = observed as i32 - 2;
        df.push(Some(residual_df));
        if residual_df <= 0 {
            continue;
        }

        let mean_x = x.iter().sum::<f64>() / observed as f64;
        let mean_y = y.iter().sum::<f64>() / observed as f64;
        let mut ss_x = 0.0;
        let mut cross_xy = 0.0;
        for i in 0..observed {
            let centered_x = x[i] - mean_x;
            ss_x += centered_x * centered_x;
            cross_xy += centered_x * (y[i] - mean_y);
        }
        if ss_x <= EPS || !ss_x.is_finite() {
            continue;
        }

        let effect = cross_xy / ss_x;
        let mut sse = 0.0;
        for i in 0..observed {
            let fitted = mean_y + effect * (x[i] - mean_x);
            let residual = y[i] - fitted;
            sse += residual * residual;
        }
        let variance = sse / residual_df as f64;
        let se = (variance / ss_x).sqrt();
        if !effect.is_finite() || !se.is_finite() {
            continue;
        }
        beta[marker] = Some(effect);
        standard_error[marker] = Some(se);
        statistic[marker] = if se > 0.0 {
            Some(effect / se)
        } else if effect > 0.0 {
            Some(f64::INFINITY)
        } else if effect < 0.0 {
            Some(f64::NEG_INFINITY)
        } else {
            Some(0.0)
        };
    }

    Ok(data_frame!(
        beta = beta,
        standard_error = standard_error,
        statistic = statistic,
        n = n,
        df = df
    ))
}

/// Compute a cross-relationship matrix with dimensions test x train.
/// @param train Numeric training genotype matrix.
/// @param test Numeric test genotype matrix with matching marker columns.
/// @return A test-by-training genomic relationship matrix.
#[extendr]
fn cross_grm_rust(train: RMatrix<f64>, test: RMatrix<f64>) -> RResult<RMatrix<f64>> {
    let (n_train, n_markers) = validate_genotypes(&train)?;
    let (n_test, test_markers) = validate_genotypes(&test)?;
    if n_markers != test_markers {
        return Err("train and test must have the same number of markers".into());
    }

    let (markers, denominator) = retained_markers(&train);
    if denominator <= EPS || !denominator.is_finite() {
        return Err("no polymorphic training markers are available for the cross-GRM".into());
    }

    let train_centered = centered_row_major(&train, &markers);
    let test_centered = centered_row_major(&test, &markers);
    let mut cross = cross_product(
        &test_centered,
        n_test,
        &train_centered,
        n_train,
        markers.len(),
    );
    for value in &mut cross {
        *value /= denominator;
    }
    Ok(numeric_matrix(cross, n_test, n_train))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_product_matches_small_reference() {
        let left = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let right = vec![2.0, 1.0, 0.0, 3.0, 4.0, 5.0];
        let result = cross_product(&left, 2, &right, 2, 3);
        assert_eq!(result, vec![4.0, 13.0, 26.0, 62.0]);
    }
}

extendr_module! {
    mod rustgwas;
    fn marker_qc_rust;
    fn vanraden_grm_rust;
    fn gwas_linear_rust;
    fn cross_grm_rust;
}
