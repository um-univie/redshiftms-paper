//! EX04/EX10/EX11. Uses archived preprocessing/hasher/clustering unchanged.
use oxidems_lib::clustering::cluster::experiment::SpectralExperiment;
use std::{env, fs::{self,File},io::{BufWriter,Write},path::Path};
fn load(input:&str,preset:&str)->SpectralExperiment {
 let mut e=if preset=="proteomics" {SpectralExperiment::proteomics()} else {SpectralExperiment::metabolomics()};
 e.ingest_files_parallel(input);e
}
fn main(){
 let args:Vec<String>=env::args().collect();let input=&args[1];let out=Path::new(&args[2]);let preset=&args[3];fs::create_dir_all(out).unwrap();
 let mut e=load(input,preset);
 let mut metadata=BufWriter::new(File::create(out.join("preprocessed.csv")).unwrap());
 writeln!(metadata,"id,identifier,charge,mz,mass,rt").unwrap();
 let mut peaks=BufWriter::new(File::create(out.join("peaks.tsv")).unwrap());
 writeln!(peaks,"id\tbin\tintensity").unwrap();
 let h=&e.engine.hasher; let nb=h.lookup_table.len();
 for s in &e.spectra {
 let m=&e.metadata[s.id as usize];
 writeln!(metadata,"{},mzspec:USI000000:{}:scan:{},{},{},{},{}",s.id,e.file_names[m.file_index],m.scan_number,s.charge(),s.precursor_mz,s.get_neutral_mass(),m.retention_time_in_seconds).unwrap();
 // Both presets use 0.05 Da: identical bin rule to SpectrumHasher::into_vector_native.
 for p in &s.spectrum.peaks {let bin=(((p.mz/0.05-h.min_mz/0.05).floor()) as usize).min(nb.saturating_sub(1));writeln!(peaks,"{}\t{}\t{}",s.id,bin,p.intensity).unwrap();}
 }
 metadata.flush().unwrap();peaks.flush().unwrap();
 let mut count=File::create(out.join("counts.txt")).unwrap();
 writeln!(count,"parsed={}\nretained={}\nunknown_charge_retained={}\nfull_bin_dimension={}\nmin_mz={}\nmax_mz={}",e.total_spectra_ingested,e.spectra.len(),e.spectra.iter().filter(|s|s.charge()==0).count(),nb,h.min_mz,h.max_mz).unwrap();
 for (name,n) in e.filter_report.stages(){writeln!(count,"filter_{name}={n}").unwrap();}
 // Exact boundary rule copied from archived mz_charge_boundaries; no refinement.
 e.spectra.sort_by(|a,b|(a.charge(),a.precursor_mz).partial_cmp(&(b.charge(),b.precursor_mz)).unwrap());
 let mut parts=BufWriter::new(File::create(out.join("partitions.csv")).unwrap());
 writeln!(parts,"partition,charge,n,mass_min,mass_max,span_da,span_tolerance_units,above_30000").unwrap();
 let mut membership=BufWriter::new(File::create(out.join("partition_members.csv")).unwrap());writeln!(membership,"partition,id").unwrap();
 let mut start=0;let mut part=0;
 for end in 1..=e.spectra.len(){
 let boundary=end==e.spectra.len() || {let a=&e.spectra[end-1];let b=&e.spectra[end];a.charge()!=b.charge() || (b.get_neutral_mass()-a.get_neutral_mass()).abs()>b.get_neutral_mass()*20e-6};
 if boundary{let first=&e.spectra[start];let last=&e.spectra[end-1];let lo=first.get_neutral_mass();let hi=last.get_neutral_mass();writeln!(parts,"{},{},{},{},{},{},{},{}",part,first.charge(),end-start,lo,hi,hi-lo,(hi-lo)/(hi*20e-6),end-start>30000).unwrap();for s in &e.spectra[start..end]{writeln!(membership,"{part},{}",s.id).unwrap();}part+=1;start=end;}
 }
 parts.flush().unwrap();membership.flush().unwrap();drop(e);
 if args.get(4).map(|s|s.as_str())==Some("audit"){return;}
 for dim in [200,400,800,1600,nb] {
  for mode in ["signed","unsigned","unhashed"] {
   if (dim==nb)!=(mode=="unhashed"){continue;}
   for eps in [0.05f32,0.1f32] {
    let mut e=load(input,preset);e.engine.epsilon=eps;e.engine.approximate_threshold=usize::MAX;e.engine.exact=false;e.engine.set_hash_size(dim);
    for (i,entry) in e.engine.hasher.lookup_table.iter_mut().enumerate(){if mode=="unsigned"{entry.1=1.0;}else if mode=="unhashed"{*entry=(i,1.0);}}
    if eps==0.05 {let mut f=BufWriter::new(File::create(out.join(format!("lookup_{mode}_{dim}.csv"))).unwrap());writeln!(f,"bin,target,sign").unwrap();for(i,(target,sign))in e.engine.hasher.lookup_table.iter().enumerate(){writeln!(f,"{i},{target},{sign}").unwrap();}}
    e.prepare_clustering();let clusters=e.cluster();e.write_results(&clusters,out.join(format!("clusters_{mode}_{dim}_{eps}.csv")).to_str().unwrap());
    println!("DONE {mode} {dim} {eps}: {} spectra",clusters.total_elements());
   }
  }
 }
}
