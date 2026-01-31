use extendr_api::prelude::*;

mod laplace;
mod bulk;

// Re-export the bulk computation function
pub use bulk::compute_posteriors_bulk;
pub use laplace::{l_lnpois_laplace_rust, fit_lnpois_laplace_rust, calc_phi_mle_laplace_rust};

/// Check if Rust backend is available
/// @export
#[extendr]
fn rust_available() -> bool {
    true
}

/// Get the number of available threads for rayon
/// @export
#[extendr]
fn rust_num_threads() -> i32 {
    rayon::current_num_threads() as i32
}

// Macro to generate exports
extendr_module! {
    mod numbat;
    fn rust_available;
    fn rust_num_threads;
    use laplace;
    use bulk;
}
