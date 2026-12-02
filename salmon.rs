// Rust implementations of the salmon module, over the salmon 2.7.0 crates.

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct SalmonIndexOpts {
    pub kmer: i64,
    pub threads: i64,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct SalmonIndexHandle {
    pub dir: String,
    pub refNames: Vec<String>,
    pub refLens: Vec<i64>,
    pub decoys: (i64, i64),
}

#[derive(Clone, Debug, Default)]
pub struct SalmonMappingSummary {
    pub fragments: i64,
    pub mapped: i64,
    pub decoy: i64,
    pub orphan: i64,
}

fn salmon_threads() -> usize {
    match std::env::var("MORLOC_THREADS").ok().and_then(|v| v.parse::<usize>().ok()) {
        Some(n) if n > 0 => n,
        _ => std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
    }
}

// The first word of each FASTA header in a plain or gzip file.
fn salmon_fasta_names(path: &str) -> Vec<String> {
    use std::io::BufRead;
    let f = std::fs::File::open(path).unwrap_or_else(|e| panic!("cannot open {}: {}", path, e));
    let mut br = std::io::BufReader::with_capacity(1 << 18, f);
    let gz = {
        let head = br.fill_buf().unwrap_or_else(|e| panic!("read error in {}: {}", path, e));
        head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b
    };
    let reader: Box<dyn BufRead> = if gz {
        Box::new(std::io::BufReader::new(flate2::bufread::MultiGzDecoder::new(br)))
    } else {
        Box::new(br)
    };
    let mut names = Vec::new();
    for line in reader.split(b'\n') {
        let line = line.unwrap_or_else(|e| panic!("read error in {}: {}", path, e));
        if line.first() == Some(&b'>') {
            let h = String::from_utf8_lossy(&line[1..]).into_owned();
            names.push(h.split_whitespace().next().unwrap_or("").to_string());
        }
    }
    names
}

pub fn salmon_build_index(opts: &SalmonIndexOpts, transcripts: &Vec<String>, decoys: &String, dir: &String) -> String {
    let mut files: Vec<std::path::PathBuf> = transcripts.iter().map(std::path::PathBuf::from).collect();
    let mut o = salmon_index::IndexBuildOptions::new(Vec::new(), std::path::PathBuf::from(dir));
    o.k = opts.kmer as usize;
    o.threads = if opts.threads > 0 { opts.threads as usize } else { salmon_threads() };
    if !decoys.is_empty() {
        std::fs::create_dir_all(dir).unwrap_or_else(|e| panic!("cannot create {}: {}", dir, e));
        let names_path = std::path::Path::new(dir).join("decoys.txt");
        std::fs::write(&names_path, salmon_fasta_names(decoys).join("\n") + "\n")
            .unwrap_or_else(|e| panic!("cannot write {}: {}", names_path.display(), e));
        files.push(std::path::PathBuf::from(decoys));
        o.decoys = Some(names_path);
    }
    o.transcripts = files;
    salmon_index::build(&o).unwrap_or_else(|e| panic!("salmon index build failed: {:#}", e));
    dir.clone()
}

// Loaded indices, by directory. An index is loaded once and lives for the
// process.
fn salmon_registry() -> &'static std::sync::Mutex<std::collections::HashMap<String, &'static salmon_index::SalmonIndex>> {
    static REG: std::sync::OnceLock<std::sync::Mutex<std::collections::HashMap<String, &'static salmon_index::SalmonIndex>>> =
        std::sync::OnceLock::new();
    REG.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

fn salmon_get(dir: &str) -> &'static salmon_index::SalmonIndex {
    let mut reg = salmon_registry().lock().unwrap_or_else(|p| p.into_inner());
    if let Some(i) = reg.get(dir) {
        return i;
    }
    let idx = salmon_index::SalmonIndex::load(dir).unwrap_or_else(|e| panic!("cannot load salmon index {}: {:#}", dir, e));
    let leaked: &'static salmon_index::SalmonIndex = Box::leak(Box::new(idx));
    reg.insert(dir.to_string(), leaked);
    leaked
}

pub fn salmon_load_index(dir: &String) -> SalmonIndexHandle {
    let idx = salmon_get(dir);
    let info = idx.info();
    let n = idx.num_refs();
    let first = info.first_decoy_index.unwrap_or(n);
    SalmonIndexHandle {
        dir: dir.clone(),
        refNames: (0..n).map(|i| idx.ref_name(i).to_string()).collect(),
        refLens: (0..n).map(|i| idx.ref_len(i) as i64).collect(),
        decoys: (first as i64, (first + info.num_decoys) as i64),
    }
}

// salmon 2.7.0's command-line defaults for selective alignment.
fn salmon_map_config() -> salmon_map::MapConfig {
    let mut c = salmon_map::MapConfig::default();
    c.align.min_score_fraction = 0.65;
    c.pair.orphan_chain_sub_thresh = 0.0;
    c.align.full_length_alignment = false;
    c.align.bandwidth = 15;
    c.pair.allow_dovetail = false;
    c.pair.orphans_require_unmapped_mate = false;
    c.align.softclip = false;
    c.align.softclip_overhangs = false;
    c.score.score_exp = 1.0;
    c.recover_orphans = false;
    c.score.decoy_thresh = 1.0;
    c.score.min_aln_prob = 1e-5;
    c.score.hard_filter = false;
    c.score.allow_decoy_orphans = false;
    c.collect.chain.chain_subopt_thresh = 0.8;
    c.pair.post_merge_chain_sub_thresh = 0.0;
    c.seed_mode = salmon_map::SeedMode::default();
    c.align.match_score = 2;
    c.align.mismatch_pen = 4;
    c.align.gap_open_pen = 6;
    c.align.gap_extend_pen = 2;
    c.collect.consensus_fraction = 1.0 - 0.35;
    c.collect.max_hit_occ = 1000;
    c
}

// salmon's --maxReadOcc: a fragment placed in more places is unmapped.
const SALMON_MAX_READ_OCC: usize = 250;

fn salmon_hits(placements: &[salmon_map::ScoredMapping]) -> Vec<BioTxHit> {
    placements
        .iter()
        .map(|m| BioTxHit {
            tx: m.tid as i64,
            // salmon-map's ref_pos is a single read's 5' end, its right end when
            // reverse; TxHit.pos is the leftmost base.
            pos: if m.status == salmon_core::MateStatus::SingleEnd { m.r1_pos as i64 } else { m.ref_pos as i64 },
            fwd: m.is_fw,
            fragLen: if m.status == salmon_core::MateStatus::PairedEndPaired { m.fragment_len as i64 } else { 0 },
            mates: match m.status {
                salmon_core::MateStatus::PairedEndLeft => 1,
                salmon_core::MateStatus::PairedEndRight => 2,
                _ => 0,
            },
            score: m.score as i64,
            weight: m.weight,
            format: m.format.map(|f| f.format_id() as i64).unwrap_or(-1),
        })
        .collect()
}

fn salmon_map_chunk(idx: &'static salmon_index::SalmonIndex, cfg: &salmon_map::MapConfig, xs: &[(BioSeqRead, BioSeqRead)]) -> Vec<BioFragHits> {
    let mut hs = piscem_rs::mapping::hit_searcher::HitSearcher::new(idx.inner());
    let mut scratch = salmon_map::MapScratch::default();
    let mut placements = Vec::new();
    let mut out = Vec::with_capacity(xs.len());
    for (r1, r2) in xs {
        salmon_map::map_read_pair_into(&mut placements, idx.inner(), &mut hs, idx, &r1.bases.bases, &r2.bases.bases, cfg, &mut scratch);
        let stats = salmon_map::take_last_map_stats();
        if placements.len() > SALMON_MAX_READ_OCC {
            placements.clear();
        }
        out.push(BioFragHits { hits: salmon_hits(&placements), decoy: stats.decoy_dominated && placements.is_empty() });
    }
    out
}

pub fn salmon_map_pairs(h: &SalmonIndexHandle, xs: &Vec<(BioSeqRead, BioSeqRead)>) -> Vec<BioFragHits> {
    salmon_map_chunk(salmon_get(&h.dir), &salmon_map_config(), xs)
}

fn salmon_map_reads_chunk(idx: &'static salmon_index::SalmonIndex, cfg: &salmon_map::MapConfig, xs: &[BioSeqRead]) -> Vec<BioFragHits> {
    let mut hs = piscem_rs::mapping::hit_searcher::HitSearcher::new(idx.inner());
    let mut scratch = salmon_map::MapScratch::default();
    let mut placements = Vec::new();
    let mut out = Vec::with_capacity(xs.len());
    for r in xs {
        salmon_map::map_single_read_into(&mut placements, idx.inner(), &mut hs, idx, &r.bases.bases, cfg, &mut scratch);
        let stats = salmon_map::take_last_map_stats();
        if placements.len() > SALMON_MAX_READ_OCC {
            placements.clear();
        }
        out.push(BioFragHits { hits: salmon_hits(&placements), decoy: stats.decoy_dominated && placements.is_empty() });
    }
    out
}

pub fn salmon_map_reads(h: &SalmonIndexHandle, xs: &Vec<BioSeqRead>) -> Vec<BioFragHits> {
    salmon_map_reads_chunk(salmon_get(&h.dir), &salmon_map_config(), xs)
}

pub fn salmon_mapping_summary(xs: &Vec<BioFragHits>) -> SalmonMappingSummary {
    let mut s = SalmonMappingSummary::default();
    for f in xs {
        s.fragments += 1;
        if !f.hits.is_empty() {
            s.mapped += 1;
            if f.hits.iter().all(|h| h.mates != 0) {
                s.orphan += 1;
            }
        } else if f.decoy {
            s.decoy += 1;
        }
    }
    s
}

pub fn salmon_merge_mapping_summary(a: &SalmonMappingSummary, b: &SalmonMappingSummary) -> SalmonMappingSummary {
    SalmonMappingSummary {
        fragments: a.fragments + b.fragments,
        mapped: a.mapped + b.mapped,
        decoy: a.decoy + b.decoy,
        orphan: a.orphan + b.orphan,
    }
}
