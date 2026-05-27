use clap::{Parser, ValueEnum};
use kostka::ehrhart::{compute_ehrhart, compute_hstar, is_palindromic, is_unimodal};
use kostka::Partition;
use num_bigint::BigInt;
use num_traits::Zero;
use std::collections::HashSet;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Clone, Copy, Debug, ValueEnum)]
enum OutputFormat {
    Table,
    Csv,
}

#[derive(Parser, Debug)]
#[command(
    name = "ribbon_hstar_scan",
    about = "Enumerate connected ribbon skew shapes and compute hstar vectors for w=1^N"
)]
struct Args {
    #[arg(long, default_value_t = 1)]
    min_size: u32,

    #[arg(long, default_value_t = 8)]
    max_size: u32,

    #[arg(long)]
    min_rows: Option<usize>,

    #[arg(long)]
    max_rows: Option<usize>,

    #[arg(long)]
    max_states: Option<usize>,

    #[arg(long)]
    skip_existing: Vec<PathBuf>,

    #[arg(long)]
    max_seconds: Option<u64>,

    #[arg(long, value_enum, default_value_t = OutputFormat::Table)]
    format: OutputFormat,

    #[arg(long)]
    include_poly: bool,

    #[arg(long)]
    no_header: bool,
}

fn main() {
    let args = Args::parse();
    let started_at = Instant::now();
    let existing = read_existing_compositions(&args.skip_existing);

    if matches!(args.format, OutputFormat::Csv) && !args.no_header {
        if args.include_poly {
            println!("n,composition,lambda,mu,degree,k1,hstar,palindromic,unimodal,elapsed_ms,polynomial");
        } else {
            println!("n,composition,lambda,mu,degree,k1,hstar,palindromic,unimodal,elapsed_ms");
        }
    }

    for n in args.min_size..=args.max_size {
        let mut rows = Vec::new();
        enumerate_compositions(n, &mut Vec::new(), &mut rows);
        if let Some(min_rows) = args.min_rows {
            rows.retain(|composition| composition.len() >= min_rows);
        }
        if let Some(max_rows) = args.max_rows {
            rows.retain(|composition| composition.len() <= max_rows);
        }
        rows.retain(|composition| {
            let comp_str = composition_string(composition);
            !existing.contains(&(n, comp_str))
        });

        if matches!(args.format, OutputFormat::Table) {
            println!("size {n}: {} ribbons", rows.len());
        }

        for composition in rows {
            if let Some(max_seconds) = args.max_seconds {
                if started_at.elapsed().as_secs() >= max_seconds {
                    eprintln!(
                        "time budget reached after {} seconds; stopping before next ribbon",
                        started_at.elapsed().as_secs()
                    );
                    return;
                }
            }
            let (lambda, mu) = ribbon_partitions(&composition);
            debug_assert!(is_connected_ribbon(&lambda, &mu));
            let weight = vec![1u32; n as usize];
            let start = Instant::now();
            let poly = compute_ehrhart(
                &lambda,
                &mu,
                &weight,
                None,
                None,
                false,
                args.max_states,
                true,
            );
            let hstar = compute_hstar(&poly);
            let elapsed_ms = start.elapsed().as_millis();
            let k1 = poly.eval(1).to_integer();
            let hstar_trimmed = trim_trailing_zeros(&hstar);
            let hstar_str = bracketed_bigints(hstar_trimmed);
            let pal = is_palindromic(&hstar);
            let uni = is_unimodal(&hstar);
            let comp_str = composition_string(&composition);

            match args.format {
                OutputFormat::Table => {
                    if args.include_poly {
                        println!(
                            "  rows=({:<15}) lambda=({:<15}) mu=({:<15}) d={:<2} K1={:<8} h={} pal={} uni={} time={}ms poly={}",
                            comp_str,
                            lambda,
                            mu,
                            poly.degree,
                            k1,
                            hstar_str,
                            pal,
                            uni,
                            elapsed_ms,
                            poly.display()
                        );
                    } else {
                        println!(
                            "  rows=({:<15}) lambda=({:<15}) mu=({:<15}) d={:<2} K1={:<8} h={} pal={} uni={} time={}ms",
                            comp_str,
                            lambda,
                            mu,
                            poly.degree,
                            k1,
                            hstar_str,
                            pal,
                            uni,
                            elapsed_ms
                        );
                    }
                }
                OutputFormat::Csv => {
                    let base = format!(
                        "{},{},{},{},{},{},{},{},{},{}",
                        n,
                        comp_str,
                        csv_field(&lambda.to_string()),
                        csv_field(&mu.to_string()),
                        poly.degree,
                        k1,
                        csv_field(&hstar_str),
                        pal,
                        uni,
                        elapsed_ms
                    );
                    if args.include_poly {
                        println!("{},{}", base, csv_field(&poly.display()));
                    } else {
                        println!("{base}");
                    }
                }
            }
        }
    }
}

fn read_existing_compositions(paths: &[PathBuf]) -> HashSet<(u32, String)> {
    let mut existing = HashSet::new();
    for path in paths {
        let Ok(contents) = std::fs::read_to_string(path) else {
            eprintln!(
                "warning: could not read skip-existing file {}",
                path.display()
            );
            continue;
        };
        for line in contents.lines() {
            if line.starts_with("n,composition,") || line.trim().is_empty() {
                continue;
            }
            let mut fields = line.splitn(3, ',');
            let Some(n_str) = fields.next() else {
                continue;
            };
            let Some(composition) = fields.next() else {
                continue;
            };
            let Ok(n) = n_str.parse::<u32>() else {
                continue;
            };
            existing.insert((n, composition.to_string()));
        }
    }
    existing
}

fn composition_string(composition: &[u32]) -> String {
    composition
        .iter()
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(".")
}

fn enumerate_compositions(n: u32, current: &mut Vec<u32>, results: &mut Vec<Vec<u32>>) {
    if n == 0 {
        results.push(current.clone());
        return;
    }
    for part in 1..=n {
        current.push(part);
        enumerate_compositions(n - part, current, results);
        current.pop();
    }
}

fn ribbon_partitions(rows: &[u32]) -> (Partition, Partition) {
    assert!(!rows.is_empty());
    let mut starts = vec![0i64; rows.len()];
    let mut ends = vec![0i64; rows.len()];
    starts[0] = 0;
    ends[0] = rows[0] as i64 - 1;
    for idx in 1..rows.len() {
        ends[idx] = starts[idx - 1];
        starts[idx] = ends[idx] - rows[idx] as i64 + 1;
    }
    let min_start = starts.iter().copied().min().unwrap();
    let shift = 1 - min_start;
    let lambda = ends
        .iter()
        .map(|end| (end + shift) as u32)
        .collect::<Vec<_>>();
    let mu = starts
        .iter()
        .map(|start| (start + shift - 1) as u32)
        .collect::<Vec<_>>();
    (Partition::from_sorted(lambda), Partition::from_sorted(mu))
}

fn is_connected_ribbon(lambda: &Partition, mu: &Partition) -> bool {
    let cells = skew_cells(lambda, mu);
    if cells.is_empty() {
        return false;
    }
    let cell_set = cells
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut stack = vec![cells[0]];
    let mut seen = std::collections::HashSet::new();
    while let Some((row, col)) = stack.pop() {
        if !seen.insert((row, col)) {
            continue;
        }
        for neighbor in [
            (row + 1, col),
            (row - 1, col),
            (row, col + 1),
            (row, col - 1),
        ] {
            if cell_set.contains(&neighbor) && !seen.contains(&neighbor) {
                stack.push(neighbor);
            }
        }
    }
    if seen.len() != cells.len() {
        return false;
    }
    for &(row, col) in &cell_set {
        if cell_set.contains(&(row + 1, col))
            && cell_set.contains(&(row, col + 1))
            && cell_set.contains(&(row + 1, col + 1))
        {
            return false;
        }
    }
    true
}

fn skew_cells(lambda: &Partition, mu: &Partition) -> Vec<(i32, i32)> {
    let mut cells = Vec::new();
    for row in 0..lambda.num_parts() {
        for col in mu.part(row) + 1..=lambda.part(row) {
            cells.push((row as i32, col as i32));
        }
    }
    cells
}

fn trim_trailing_zeros(values: &[BigInt]) -> &[BigInt] {
    let end = values
        .iter()
        .rposition(|value| !value.is_zero())
        .map(|idx| idx + 1)
        .unwrap_or(0);
    &values[..end]
}

fn bracketed_bigints(values: &[BigInt]) -> String {
    format!(
        "[{}]",
        values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn csv_field(value: &str) -> String {
    if value.contains(',') || value.contains('"') || value.contains(' ') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_string()
    }
}
