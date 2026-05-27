use clap::{Parser, ValueEnum};
use kostka::ehrhart::{compute_ehrhart, compute_hstar, EhrhartPoly};
use kostka::gt_dim::gt_polytope_dim_full;
use kostka::kostka_dp::skew_kostka;
use kostka::Partition;
use mysql::prelude::*;
use mysql::*;
use num_bigint::BigInt;
use num_traits::Zero;
use std::collections::HashSet;
use std::panic;
use std::time::{Duration, Instant};

const CREATE_TABLE: &str = r"
CREATE TABLE IF NOT EXISTS gt_ehrhart (
    id              BIGINT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    n               INT UNSIGNED NOT NULL,
    lambda          VARCHAR(255) NOT NULL,
    mu              VARCHAR(255) NOT NULL DEFAULT '',
    weight          VARCHAR(255) NOT NULL,
    upper_flags     VARCHAR(255) NOT NULL DEFAULT '',
    lower_flags     VARCHAR(255) NOT NULL DEFAULT '',
    kostka          TEXT NOT NULL,
    dimension       INT,
    polynomial      TEXT,
    hstar           TEXT,
    elapsed_ms      BIGINT UNSIGNED,
    created_at      TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
    UNIQUE KEY uq_shape (lambda, mu, weight, upper_flags, lower_flags)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4;
";

#[derive(Parser, Debug)]
#[command(
    name = "ktt_search",
    about = "DB-backed search for negative monomial coefficients in GT Ehrhart polynomials"
)]
struct Args {
    /// Minimum |lambda|
    #[arg(long)]
    min_n: u32,

    /// Maximum |lambda|
    #[arg(long)]
    max_n: u32,

    /// MariaDB connection URL, also read from KOSTKA_DB_URL
    #[arg(long, env = "KOSTKA_DB_URL")]
    db_url: String,

    /// Include connected skew shapes lambda/mu in addition to straight shapes
    #[arg(long)]
    skew: bool,

    /// Search only connected skew shapes, excluding straight shapes
    #[arg(long)]
    skew_only: bool,

    /// Skip the all-ones weight; useful after SYT-style families have been heavily searched
    #[arg(long)]
    skip_all_ones: bool,

    /// Skip single-part weights
    #[arg(long, default_value_t = true)]
    skip_single_part: bool,

    /// Only use lambda with at least this many parts
    #[arg(long)]
    min_lambda_parts: Option<usize>,

    /// Only use lambda with at most this many parts
    #[arg(long)]
    max_lambda_parts: Option<usize>,

    /// Only use weights with at least this many parts
    #[arg(long)]
    min_weight_parts: Option<usize>,

    /// Only use weights with at most this many parts
    #[arg(long)]
    max_weight_parts: Option<usize>,

    /// Only use weights whose largest part is at most this value
    #[arg(long)]
    max_weight_part: Option<u32>,

    /// Only use weights with at most this many parts greater than 1
    #[arg(long)]
    max_nonones: Option<usize>,

    /// Minimum GT dimension to compute
    #[arg(long, default_value_t = 12)]
    min_dim: usize,

    /// Maximum GT dimension to compute
    #[arg(long)]
    max_dim: Option<usize>,

    /// Abort a DP if any level exceeds this many states
    #[arg(long)]
    max_states: Option<usize>,

    /// Stop after computing this many new rows
    #[arg(long)]
    limit: Option<usize>,

    /// Stop after this many seconds, after the current row finishes
    #[arg(long, default_value_t = 50)]
    max_seconds: u64,

    /// Do not start a new row unless this many seconds remain beyond the slowest finished row
    #[arg(long, default_value_t = 8)]
    safety_seconds: u64,

    /// Candidate ranking strategy
    #[arg(long, value_enum, default_value_t = RankMode::Mixed)]
    rank: RankMode,

    /// Print candidates without computing or inserting rows
    #[arg(long)]
    dry_run: bool,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum RankMode {
    /// Prefer mixed weights with many 2s/3s, then higher dimension
    Mixed,
    /// Prefer highest dimension first
    Dimension,
    /// Preserve partition enumeration order
    Natural,
}

#[derive(Clone, Debug)]
struct Candidate {
    lambda: Partition,
    mu: Partition,
    weight: Vec<u32>,
    dimension: usize,
    score: i64,
}

struct ComputedRow {
    kostka: String,
    dimension: Option<i32>,
    polynomial: Option<EhrhartPoly>,
    hstar: Option<Vec<BigInt>>,
}

fn main() {
    dotenv::dotenv().ok();
    let args = Args::parse();
    let deadline = Instant::now() + Duration::from_secs(args.max_seconds);

    let opts = Opts::from_url(&args.db_url).unwrap_or_else(|err| {
        eprintln!("invalid database URL: {err}");
        std::process::exit(1);
    });
    let pool = Pool::new(opts).unwrap_or_else(|err| {
        eprintln!("failed to connect to database: {err}");
        std::process::exit(1);
    });
    if !args.dry_run {
        let mut conn = pool.get_conn().expect("failed to get DB connection");
        conn.query_drop(CREATE_TABLE)
            .expect("failed to create gt_ehrhart table");
    }

    eprintln!(
        "ktt_search: n={}..{}, skew={}, skew_only={}, min_dim={}, max_dim={:?}, rank={:?}",
        args.min_n, args.max_n, args.skew, args.skew_only, args.min_dim, args.max_dim, args.rank
    );

    let mut total_seen = 0usize;
    let mut total_candidates = 0usize;
    let mut total_computed = 0usize;
    let mut total_existing = 0usize;
    let mut total_errors = 0usize;
    let mut slowest_elapsed = Duration::ZERO;

    'outer: for n in args.min_n..=args.max_n {
        let mut candidates = collect_candidates(&args, &pool, n, &mut total_existing);
        total_seen += candidates.len() + total_existing;
        rank_candidates(&mut candidates, args.rank);
        total_candidates += candidates.len();
        eprintln!(
            "|lambda|={n}: {} fresh candidates after DB skip",
            candidates.len()
        );

        for candidate in candidates {
            if Instant::now() >= deadline {
                eprintln!("time budget reached; stopping after current checkpoint");
                break 'outer;
            }
            let remaining = deadline.saturating_duration_since(Instant::now());
            if slowest_elapsed > Duration::ZERO
                && remaining <= slowest_elapsed + Duration::from_secs(args.safety_seconds)
            {
                eprintln!(
                    "remaining budget {:?} is too small after slowest row {:?}; stopping",
                    remaining, slowest_elapsed
                );
                break 'outer;
            }
            if args.limit.is_some_and(|limit| total_computed >= limit) {
                eprintln!("row limit reached");
                break 'outer;
            }

            if args.dry_run {
                eprintln!(
                    "[dry] dim={} score={} lambda={} mu={} w={}",
                    candidate.dimension,
                    candidate.score,
                    parts_str(&candidate.lambda),
                    parts_str(&candidate.mu),
                    vec_str(&candidate.weight)
                );
                total_computed += 1;
                continue;
            }

            let lambda_str = parts_str(&candidate.lambda);
            let mu_str = parts_str(&candidate.mu);
            let weight_str = vec_str(&candidate.weight);
            let started = Instant::now();
            let result = panic::catch_unwind(panic::AssertUnwindSafe(|| {
                compute_one(&candidate, args.max_states)
            }));
            let elapsed = started.elapsed();
            slowest_elapsed = slowest_elapsed.max(elapsed);
            let elapsed_ms = elapsed.as_millis() as u64;

            match result {
                Ok(row) => {
                    if let Some(poly) = &row.polynomial {
                        if poly.has_negative_coefficient() {
                            eprintln!("!!! KTT COUNTEREXAMPLE FOUND !!!");
                            eprintln!("  lambda = ({lambda_str})");
                            eprintln!("  mu     = ({mu_str})");
                            eprintln!("  weight = ({weight_str})");
                            eprintln!("  degree = {}", candidate.dimension);
                            eprintln!("  poly   = {}", poly.display());
                            if let Some(hstar) = &row.hstar {
                                eprintln!("  h*     = {}", hstar_json(hstar));
                            }
                            insert_row(
                                &pool,
                                n,
                                &lambda_str,
                                &mu_str,
                                &weight_str,
                                &row,
                                elapsed_ms,
                            );
                            std::process::exit(2);
                        }
                    }

                    insert_row(
                        &pool,
                        n,
                        &lambda_str,
                        &mu_str,
                        &weight_str,
                        &row,
                        elapsed_ms,
                    );
                    total_computed += 1;
                    eprintln!(
                        "ok #{total_computed}: dim={} {:>6}ms lambda=({lambda_str}) mu=({mu_str}) w=({weight_str})",
                        candidate.dimension, elapsed_ms
                    );
                }
                Err(_) => {
                    total_errors += 1;
                    eprintln!(
                        "skip panic/state-limit: dim={} lambda=({lambda_str}) mu=({mu_str}) w=({weight_str})",
                        candidate.dimension
                    );
                }
            }
        }
    }

    eprintln!(
        "done: seen={}, fresh_candidates={}, existing_skipped={}, computed={}, errors={}",
        total_seen, total_candidates, total_existing, total_computed, total_errors
    );
}

fn collect_candidates(
    args: &Args,
    pool: &Pool,
    n: u32,
    total_existing: &mut usize,
) -> Vec<Candidate> {
    let mut candidates = Vec::new();
    for lambda in Partition::all_of_size(n) {
        if args
            .min_lambda_parts
            .is_some_and(|min_parts| lambda.num_parts() < min_parts)
        {
            continue;
        }
        if args
            .max_lambda_parts
            .is_some_and(|max_parts| lambda.num_parts() > max_parts)
        {
            continue;
        }
        let inners = if args.skew || args.skew_only {
            inner_shapes(&lambda)
        } else {
            vec![Partition::empty()]
        };
        for mu in inners {
            if args.skew_only && mu.is_empty() {
                continue;
            }
            if !args.skew && !args.skew_only && !mu.is_empty() {
                continue;
            }
            let skew_size = lambda.size().saturating_sub(mu.size());
            if skew_size == 0 {
                continue;
            }
            let lambda_str = parts_str(&lambda);
            let mu_str = parts_str(&mu);
            let done = already_computed(pool, &lambda_str, &mu_str);
            let weights = Partition::all_of_size(skew_size);
            for weight_partition in weights {
                let weight = weight_partition.parts().to_vec();
                if args.skip_single_part && weight.len() == 1 {
                    continue;
                }
                if args.skip_all_ones && weight.iter().all(|&part| part == 1) {
                    continue;
                }
                if args
                    .min_weight_parts
                    .is_some_and(|min_parts| weight.len() < min_parts)
                {
                    continue;
                }
                if args
                    .max_weight_parts
                    .is_some_and(|max_parts| weight.len() > max_parts)
                {
                    continue;
                }
                if args
                    .max_weight_part
                    .is_some_and(|max_part| weight.first().is_some_and(|&part| part > max_part))
                {
                    continue;
                }
                if args.max_nonones.is_some_and(|max_nonones| {
                    weight.iter().filter(|&&part| part > 1).count() > max_nonones
                }) {
                    continue;
                }
                if !dominates(&lambda, &weight) {
                    continue;
                }
                let weight_str = vec_str(&weight);
                if done.contains(&weight_str) {
                    *total_existing += 1;
                    continue;
                }
                let Some(dimension) =
                    gt_polytope_dim_full(lambda.parts(), mu.parts(), &weight, None, None)
                else {
                    continue;
                };
                if dimension < args.min_dim {
                    continue;
                }
                if args.max_dim.is_some_and(|max_dim| dimension > max_dim) {
                    continue;
                }
                candidates.push(Candidate {
                    score: candidate_score(&weight, dimension),
                    lambda: lambda.clone(),
                    mu: mu.clone(),
                    weight,
                    dimension,
                });
            }
        }
    }
    candidates
}

fn rank_candidates(candidates: &mut [Candidate], mode: RankMode) {
    match mode {
        RankMode::Natural => {}
        RankMode::Dimension => candidates.sort_by(|a, b| {
            b.dimension
                .cmp(&a.dimension)
                .then_with(|| b.score.cmp(&a.score))
                .then_with(|| a.lambda.cmp(&b.lambda))
                .then_with(|| a.weight.cmp(&b.weight))
        }),
        RankMode::Mixed => candidates.sort_by(|a, b| {
            b.score
                .cmp(&a.score)
                .then_with(|| b.dimension.cmp(&a.dimension))
                .then_with(|| a.lambda.cmp(&b.lambda))
                .then_with(|| a.weight.cmp(&b.weight))
        }),
    }
}

fn candidate_score(weight: &[u32], dimension: usize) -> i64 {
    let ones = weight.iter().filter(|&&part| part == 1).count() as i64;
    let twos = weight.iter().filter(|&&part| part == 2).count() as i64;
    let threes = weight.iter().filter(|&&part| part == 3).count() as i64;
    let large = weight.iter().filter(|&&part| part >= 4).count() as i64;
    let distinct = weight.windows(2).filter(|pair| pair[0] != pair[1]).count() as i64 + 1;
    40 * twos + 20 * threes + 8 * large + 3 * distinct + dimension as i64 - ones
}

fn already_computed(pool: &Pool, lambda: &str, mu: &str) -> HashSet<String> {
    let mut conn = pool.get_conn().expect("failed to get DB connection");
    let rows: Vec<String> = conn
        .exec(
            "SELECT weight FROM gt_ehrhart \
             WHERE lambda = ? AND mu = ? AND upper_flags = '' AND lower_flags = ''",
            (lambda, mu),
        )
        .unwrap_or_default();
    rows.into_iter().collect()
}

fn compute_one(candidate: &Candidate, max_states: Option<usize>) -> ComputedRow {
    if candidate.mu.is_empty() {
        let poly = compute_ehrhart(
            &candidate.lambda,
            &candidate.mu,
            &candidate.weight,
            None,
            None,
            false,
            max_states,
            true,
        );
        let kostka_str = poly.eval(1).to_integer().to_string();
        let hstar = compute_hstar(&poly);
        return ComputedRow {
            kostka: kostka_str,
            dimension: Some(candidate.dimension as i32),
            polynomial: Some(poly),
            hstar: Some(hstar),
        };
    }

    let kostka = skew_kostka(
        &candidate.lambda,
        &candidate.mu,
        &candidate.weight,
        max_states,
        true,
    );
    let kostka_str = kostka.to_string();
    if kostka.is_zero() {
        return ComputedRow {
            kostka: kostka_str,
            dimension: None,
            polynomial: None,
            hstar: None,
        };
    }

    let poly = compute_ehrhart(
        &candidate.lambda,
        &candidate.mu,
        &candidate.weight,
        None,
        None,
        false,
        max_states,
        true,
    );
    let hstar = compute_hstar(&poly);
    ComputedRow {
        kostka: kostka_str,
        dimension: Some(candidate.dimension as i32),
        polynomial: Some(poly),
        hstar: Some(hstar),
    }
}

fn insert_row(
    pool: &Pool,
    n: u32,
    lambda: &str,
    mu: &str,
    weight: &str,
    row: &ComputedRow,
    elapsed_ms: u64,
) {
    let polynomial = row.polynomial.as_ref().map(EhrhartPoly::display);
    let hstar = row.hstar.as_ref().map(|h| hstar_json(h));
    let mut conn = pool.get_conn().expect("failed to get DB connection");
    conn.exec_drop(
        r"INSERT IGNORE INTO gt_ehrhart
          (n, lambda, mu, weight, upper_flags, lower_flags,
           kostka, dimension, polynomial, hstar, elapsed_ms)
          VALUES (?, ?, ?, ?, '', '', ?, ?, ?, ?, ?)",
        (
            n,
            lambda,
            mu,
            weight,
            &row.kostka,
            row.dimension,
            &polynomial,
            &hstar,
            elapsed_ms,
        ),
    )
    .expect("failed to insert gt_ehrhart row");
}

fn inner_shapes(lambda: &Partition) -> Vec<Partition> {
    let mut result = vec![Partition::empty()];
    for size in 1..lambda.size() {
        for mu in Partition::all_of_size_bounded(size, lambda.num_parts(), lambda.parts()[0]) {
            if mu.partition_less_equal(lambda) && valid_skew(lambda, &mu) {
                result.push(mu);
            }
        }
    }
    result
}

fn valid_skew(lambda: &Partition, mu: &Partition) -> bool {
    for row in 0..lambda.num_parts() {
        if lambda.part(row) <= mu.part(row) {
            return false;
        }
    }
    for row in 0..lambda.num_parts().saturating_sub(1) {
        if mu.part(row) >= lambda.part(row + 1) {
            return false;
        }
    }
    true
}

fn dominates(lambda: &Partition, weight: &[u32]) -> bool {
    let mut shape_sum = 0u32;
    let mut weight_sum = 0u32;
    for idx in 0..lambda.num_parts().max(weight.len()) {
        shape_sum += lambda.part(idx);
        weight_sum += weight.get(idx).copied().unwrap_or(0);
        if shape_sum < weight_sum {
            return false;
        }
    }
    true
}

fn parts_str(partition: &Partition) -> String {
    partition
        .parts()
        .iter()
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn vec_str(parts: &[u32]) -> String {
    parts
        .iter()
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn hstar_json(hstar: &[BigInt]) -> String {
    let entries = hstar
        .iter()
        .map(|entry| format!("\"{entry}\""))
        .collect::<Vec<_>>();
    format!("[{}]", entries.join(","))
}
