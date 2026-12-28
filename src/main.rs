//! The mmhap command.

use clap::Parser;

#[derive(Parser)]
#[command(
    name = "mmhap",
    version,
    about = "Compares the two haplotypes of a diploid assembly (no commands yet)",
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {}

fn main() {
    Cli::parse();
}
