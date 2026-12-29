//! The mmhap command.

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmhap::{compare, paftools, support};
use mmio::log::{fmt, step, warn};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(
    name = "mmhap",
    version,
    about = "Compares the two haplotypes of a diploid assembly: SNPs, indels and heterozygosity",
    long_about = "mmhap: compares the two haplotypes of a diploid assembly: SNPs, indels and heterozygosity",
    propagate_version = true,
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: mmio::log::LongLogArgs,
}

#[derive(Subcommand)]
enum Cmd {
    /// SNPs and indels from an alignment of haplotype 2 with haplotype 1
    #[command(after_help = CALL_HELP)]
    Call(CallArgs),
}

const CALL_HELP: &str = "\
Examples:
  minimap2 -cx asm5 --cs hap1.fa hap2.fa > aln.paf      # or: mmat align -F pafx hap2.fa hap1.fa
  mmhap call --paf aln.paf hap1.fa hap2.fa -o birch
  mmhap call --paftools --paf aln.paf -f hap1.fa -s birch > birch.vcf

The PAF needs each alignment's path: cg:Z: with = and X, or cs:Z:. The allelic alignments are
picked one to one, by chain score (mmat net), so each base of either haplotype is compared once.

Writes PREFIX.vcf.gz (on haplotype 1's coordinates, indels left-aligned, GT 0|1),
PREFIX.windows.tsv, PREFIX.blocks.tsv and PREFIX.summary.tsv. Rates are per callable base: a base
of haplotype 1 aligned with one of haplotype 2, both A, C, G or T. Tables count from 0, ends
excluded; the VCF from 1. Index the VCF with `tabix -p vcf`.

--reads TABLE looks up a k-mer of each allele in the reads' k-mer table. KC1 and KC2 are the counts.
FILTER is PASS where each allele is there once, unseen where one is not in the reads, multi where
one is there more than once (on both haplotypes, or a repeat) and nokmer where no k-mer tells.

--paftools gives what paftools.js call (minimap2 2.28) gives, on stdout or in -o FILE, with its
errors put right: QSTRAND, coverage where alignments partly overlap a deletion, and indels at the
ends of a sequence.";

#[derive(clap::Args)]
struct CallArgs {
    /// Haplotype 1, whose coordinates are used: FASTA, plain or BGZF
    #[arg(required_unless_present = "paftools", conflicts_with = "paftools")]
    hap1: Option<PathBuf>,
    /// Haplotype 2
    #[arg(required_unless_present = "paftools", conflicts_with = "paftools")]
    hap2: Option<PathBuf>,
    /// The alignment, haplotype 2 (query) against haplotype 1 (target): PAF, plain or compressed;
    /// `-` for stdin
    #[arg(long, value_name = "PAF")]
    paf: PathBuf,
    /// K-mer table of the reads (FastK or mmkt, .ktab): checks that both alleles are in them
    #[arg(long, value_name = "KTAB", conflicts_with = "paftools")]
    reads: Option<PathBuf>,
    /// Prefix of the output files; with --paftools, the output file [default there: stdout]
    #[arg(short = 'o', long, value_name = "PREFIX", required_unless_present = "paftools")]
    output: Option<PathBuf>,
    /// Window length in windows.tsv
    #[arg(short = 'W', long, value_name = "BP", default_value_t = 100_000, value_parser = clap::value_parser!(u64).range(1..), conflicts_with = "paftools")]
    window: u64,
    /// Sample name in the VCF
    #[arg(short = 's', long, value_name = "NAME", default_value = "sample")]
    sample: String,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,

    /// Call as `paftools.js call` (minimap2) does: text, or VCF with -f
    #[arg(long, help_heading = "As paftools.js call")]
    paftools: bool,
    /// Shortest alignment that counts as coverage
    #[arg(short = 'l', value_name = "INT", default_value_t = 10_000, conflicts_with = "hap1", help_heading = "As paftools.js call")]
    min_cov_len: u64,
    /// Shortest alignment to call variants from
    #[arg(short = 'L', value_name = "INT", default_value_t = 50_000, conflicts_with = "hap1", help_heading = "As paftools.js call")]
    min_var_len: u64,
    /// Lowest mapping quality
    #[arg(short = 'q', value_name = "INT", default_value_t = 5, conflicts_with = "hap1", help_heading = "As paftools.js call")]
    min_mapq: u8,
    /// Indels from this long are counted as long
    #[arg(short = 'g', value_name = "INT", default_value_t = 50, conflicts_with = "hap1", help_heading = "As paftools.js call")]
    gap: u64,
    /// Haplotype 1, to write VCF
    #[arg(short = 'f', value_name = "FASTA", conflicts_with = "hap1", help_heading = "As paftools.js call")]
    reference: Option<PathBuf>,
}

impl CallArgs {
    /// The files written.
    fn outputs(&self) -> Vec<PathBuf> {
        match &self.output {
            None => vec![],
            Some(p) if self.paftools => vec![p.clone()],
            Some(p) => ["vcf.gz", "windows.tsv", "blocks.tsv", "summary.tsv"]
                .iter()
                .map(|x| {
                    let mut o = p.clone().into_os_string();
                    o.push(".");
                    o.push(x);
                    o.into()
                })
                .collect(),
        }
    }
}

fn open_fasta(path: &Path, threads: usize) -> Result<mmft::Indexed> {
    mmft::Indexed::open_or_build(path, threads).with_context(|| format!("cannot read {}", path.display()))?.with_context(|| {
        format!(
            "{0} cannot be read at random: it must be plain FASTA or BGZF (`mmft seq {0} -o hap.fa.gz` writes BGZF), \
             with lines of even length",
            path.display()
        )
    })
}

fn call_paftools(a: &CallArgs, threads: usize) -> Result<()> {
    let opts = paftools::Options {
        min_cov_len: a.min_cov_len,
        min_var_len: a.min_var_len,
        min_mapq: a.min_mapq,
        gap: a.gap,
        sample: a.sample.clone(),
    };
    let reference = a.reference.as_deref().map(|f| open_fasta(f, threads)).transpose()?;
    let input = paftools::Input::read(&a.paf, threads, &opts)?;
    step!("read {} alignments", fmt::count(input.read));
    let out: Box<dyn Write> = match &a.output {
        Some(p) => Box::new(std::fs::File::create(p).with_context(|| format!("cannot create {}", p.display()))?),
        None => Box::new(std::io::stdout().lock()),
    };
    let mut out = BufWriter::with_capacity(1 << 18, out);
    let n = paftools::call(&input, reference.as_ref(), &opts, &mut out)?;
    out.flush()?;
    if n.no_cs > 0 {
        warn!("nothing is called from {} alignments without a cs:Z: tag (minimap2 --cs writes it)", fmt::count(n.no_cs));
    }
    eprint!("{}", n.report(opts.gap));
    Ok(())
}

fn call(a: &CallArgs, threads: usize, prov: &mmio::Provenance) -> Result<()> {
    if a.paftools {
        return call_paftools(a, threads);
    }
    let (Some(h1), Some(h2)) = (&a.hap1, &a.hap2) else { bail!("give both haplotypes") };
    let [vcf, windows, blocks, summary] = &a.outputs()[..] else { bail!("give an output prefix (-o)") };
    let (hap1, hap2) = (open_fasta(h1, threads)?, open_fasta(h2, threads)?);
    let alns = compare::read_paf(&a.paf, &hap1, &hap2, threads)?;
    step!("read {} alignments", fmt::count(alns.len() as u64));
    let opts = compare::Options { window: a.window, sample: a.sample.clone(), threads, ..Default::default() };
    let out = compare::Outputs { vcf, provenance: prov.wanted(Some(vcf)).then(|| prov.vcf_line()) };
    let reads = a.reads.as_deref().map(support::Reads::open).transpose()?;
    let c = compare::compare(alns, &hap1, &hap2, reads.as_ref(), &opts, &out)?;
    let head = |p: &Path| if prov.wanted(Some(p)) { prov.table_line() } else { String::new() };
    for (p, table) in
        [(windows, c.windows_table(&hap1, a.window)), (blocks, c.blocks_table(&hap1, &hap2)), (summary, c.summary.table())]
    {
        let mut h = head(p);
        if !h.is_empty() && !h.ends_with('\n') {
            h.push('\n');
        }
        std::fs::write(p, h + &table).with_context(|| format!("cannot write {}", p.display()))?;
    }
    let (s, n) = (&c.summary, &c.summary.n);
    let of = |a: u64, b: u64| if b == 0 { 0.0 } else { a as f64 / b as f64 };
    step!(
        "{} allelic blocks; {} of haplotype 1's {} bases callable ({:.1}%)",
        fmt::count(s.blocks as u64),
        fmt::count(n.callable),
        fmt::count(s.hap1_bases),
        100.0 * of(n.callable, s.hap1_bases)
    );
    step!(
        "{} SNPs ({:.3} per kb), {} insertions, {} deletions, {} complex",
        fmt::count(n.snps),
        1000.0 * of(n.snps, n.callable),
        fmt::count(n.insertions),
        fmt::count(n.deletions),
        fmt::count(n.complex)
    );
    if let Some((k, d)) = s.reads {
        let pc = |a: u64| 100.0 * of(a, n.snps);
        let [yes, unseen, multi, unknown] = n.reads.snps;
        step!(
            "reads: {k}-mers, one copy {:.1} deep; SNPs: {:.1}% confirmed, {:.1}% with an allele unseen, {:.1}% over one copy, {:.1}% not known",
            d.one, pc(yes), pc(unseen), pc(multi), pc(unknown)
        );
    }
    if s.ambiguous > 0 {
        warn!("{} indels left out: they hold ambiguous bases other than N", fmt::count(s.ambiguous));
    }
    if s.at_edge > 0 {
        mmio::log::detail!(
            "{} indels are in a repeat at the start of their block and stay there; bcftools norm would move them on",
            fmt::count(s.at_edge)
        );
    }
    step!("wrote {}, and windows.tsv, blocks.tsv and summary.tsv beside it", vcf.display());
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    let Cmd::Call(a) = &cli.cmd;
    let threads = a.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads);
    // a table may be named without its extension
    let ktab = a.reads.as_ref().map(|p| if p.extension().is_some_and(|x| x == "ktab") { p.clone() } else { PathBuf::from(format!("{}.ktab", p.display())) });
    let inputs: Vec<PathBuf> = [Some(&a.paf), a.hap1.as_ref(), a.hap2.as_ref(), a.reference.as_ref(), ktab.as_ref()].into_iter().flatten().cloned().collect();
    let outputs = a.outputs();
    if let Err(e) = check_outputs(&inputs, outputs.iter().map(|p| p.as_path()).chain(cli.log.file())) {
        eprintln!("mmhap: error: {e}");
        std::process::exit(2);
    }
    let prov = mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance || a.paftools)
        .inputs(inputs.iter().filter(|p| p.as_os_str() != "-"));
    let run_log = mmio::log::init(
        mmio::log::config!()
            .command("call")
            .level(cli.log.level())
            .log_file(cli.log.file())
            .threads(threads)
            .data_to_stdout(a.output.is_none())
            .inputs(&inputs)
            .provenance(&prov),
    );
    let run_log = match run_log {
        Ok(r) => r,
        Err(e) => {
            eprintln!("mmhap: error: cannot write the run log: {e}");
            std::process::exit(1);
        }
    };
    match call(a, threads, &prov) {
        Ok(()) => drop(run_log),
        // a closed pipe (`| head`) ends the output quietly
        Err(e) if e.chain().any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)) => {
            run_log.exit(0)
        }
        Err(e) => run_log.fail(format!("{e:#}")),
    }
}

/// An output must not be an input.
fn check_outputs<'a>(inputs: &[PathBuf], outputs: impl Iterator<Item = &'a Path>) -> Result<()> {
    for o in outputs {
        for i in inputs {
            if let (Ok(x), Ok(y)) = (std::fs::canonicalize(o), std::fs::canonicalize(i))
                && x == y
            {
                bail!("{} is an input: write the output elsewhere", o.display());
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    #[test]
    fn the_command_line_is_consistent() {
        Cli::command().debug_assert();
    }
}
