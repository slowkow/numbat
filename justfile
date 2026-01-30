# numbat development tasks
# Run `just --list` to see available recipes

# Default recipe - show available commands
default:
    @just --list

# Build and check package for CRAN submission
check:
    R CMD build .
    R CMD check --as-cran numbat_*.tar.gz

# Build package tarball only
build:
    R CMD build .

# Install package from source
install:
    R CMD INSTALL .

# Run tests with devtools
test:
    Rscript -e "devtools::load_all(); devtools::test()"
    
# Run a quick test (no reloading)
test-quick:
    Rscript -e "testthat::test_local()"

# Build pkgdown site (clears cache first)
site:
    rm -rf docs
    rm -rf vignettes/*_cache vignettes/*_files
    Rscript -e "devtools::load_all(); pkgdown::build_site()"

# Build pkgdown site without clearing cache
site-quick:
    Rscript -e "devtools::load_all(); pkgdown::build_site()"

# Preview pkgdown site locally
site-preview:
    Rscript -e "pkgdown::preview_site()"

# Generate documentation with roxygen2
document:
    Rscript -e "devtools::document()"

# Load package and open R console for interactive testing
console:
    R -e "devtools::load_all(); cat('numbat loaded.\n')" --interactive

# Run R CMD check without building tarball (faster)
check-quick:
    Rscript -e "devtools::check()"

# Check package on multiple platforms via rhub
check-rhub:
    Rscript -e "rhub::check_for_cran()"

# Lint the R code
lint:
    Rscript -e "lintr::lint_package()"

# Show test coverage
coverage:
    Rscript -e "covr::package_coverage()"

# Clean build artifacts
clean:
    rm -rf src/*.o src/*.so
    rm -rf numbat_*.tar.gz
    rm -rf numbat.Rcheck
    rm -rf docs
    rm -rf vignettes/*_cache vignettes/*_files

# Clean and rebuild everything
rebuild: clean document build check

# Update package dependencies
deps:
    Rscript -e "devtools::install_deps(dependencies = TRUE)"

# Run a benchmark script from dev/
benchmark script="benchmark_parDist.R":
    Rscript dev/{{script}}

# Show package version
version:
    @grep "^Version:" DESCRIPTION | cut -d' ' -f2

# Bump patch version (e.g., 0.1.0 -> 0.1.1)
bump-patch:
    Rscript -e "usethis::use_version('patch')"

# Bump minor version (e.g., 0.1.0 -> 0.2.0)
bump-minor:
    Rscript -e "usethis::use_version('minor')"

# Pull changes on remote Ubuntu machine and rebuild
remote-build:
    ssh popos 'cd ~/src/numbat && git pull && R CMD INSTALL .'

# Pull and test on remote Ubuntu machine
remote-test:
    ssh popos 'cd ~/src/numbat && git pull && R CMD INSTALL . && Rscript -e "testthat::test_local()"'

# Pull and build site on remote Ubuntu machine
remote-site:
    ssh popos 'cd ~/src/numbat && git pull && R CMD INSTALL . && rm -rf vignettes/*_cache && Rscript -e "pkgdown::build_site()"'
