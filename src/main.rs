use core::panic;

use rust_htslib::{bam, bam::Read};

/* 
use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::record::Record as BamRecord;
use rust_htslib::bam::Read;
use rust_htslib::htslib::uint;
*/
use rust_htslib::bam::record::Record as BamRecord;

#[derive(Clone)]
pub struct Region {
    pub start: i64,
    pub end: i64,
}
impl Region {
    /// Compute length. Note that coordinates are inclusive
    pub fn len(&self) -> i64 {
        self.end - self.start+1 
    }
}


//use rand::{thread_rng, Rng};
use rand::prelude::*;



pub fn process_cell(
    rng: &mut ThreadRng,
    cell_id: &[u8],
    reads: &mut Vec<Region>
) {



    //Sort all reads by starting position
    reads.sort_by(|a,b| a.start.cmp(&b.start));

    //Get number with optimal read count?


    //Get random subsets, with reads 10,100,1000,10000, etc  10**n
    let induct_reads = 100;
    let mut cur_num_reads = induct_reads;

    while cur_num_reads <= reads.len() {


        reads.shuffle(rng);

        let subset_reads = reads.get(0..cur_num_reads).expect("failed to get subset");
        let subset_reads: Vec<Region> = Vec::from(subset_reads);

        //Sort all reads by starting position
        reads.sort_by(|a,b| a.start.cmp(&b.start));


        let union_len = compute_union_len(&reads);


        reads.shuffle(rng);
        let union_len_ideal = compute_union_len(&reads);

        cur_num_reads *= induct_reads;
    }   



}

/// Compute length of union of reads; must be sorted
pub fn compute_union_len(reads: &Vec<Region>) -> i64 {
    let mut it_reads = reads.iter();
    let last_read = it_reads.next();
    //Need at least one read to iterate
    if let Some(last_read) = last_read {
        let mut tot_len = last_read.len();
        let mut last_end = last_read.end;
        //Loop over remaining reads
        while let Some(next_read) = it_reads.next() {
            if next_read.start < last_end {
                //The read is overlapping
                tot_len += next_read.end - last_end
            } else {
                //The read is disjoint
                tot_len += next_read.len();
            }
            last_end = next_read.end;
        }
        tot_len
    } else {
        0
    }
}


fn main() {

    let mut rng = rand::rng();


    let mut bam = bam::Reader::from_path(&"/husky/henriksson/atrandi/v6_251128_jyoti_mock_bulk/unsorted_aligned.1.bam").unwrap();
    let mut list_frag:Vec<Region> = Vec::new();
    let mut last_cell_id:Vec<u8> = Vec::new();
    //For all cells
    loop {
        let mut record = BamRecord::new();
        if let Some(res) = bam.read(&mut record) {
            if res.is_err() {
                panic!("Failed to read record");
            }
            
            //Figure out the cell barcode. In one format, this is before the first :
            let read_name = record.qname();
            let mut splitter = read_name.split(|b| *b == b':');
            let cell_id = splitter
                .next()
                .expect("Could not parse cellID from read name");

            if last_cell_id!=cell_id {
                //Process cell
                process_cell(
                    &mut rng,
                    last_cell_id.as_slice(),
                    &mut list_frag
                );

                //Start working on the next cell
                list_frag.clear();
                last_cell_id = Vec::from(cell_id);
            }

            //Check if the read mapped
            let flags = record.flags();
            if flags & 0x4 == 0 {
                //Count this as a mapping read. Next get chromosome ID
                //    let  header = bam.header();

                let chr = bam.header().tid2name(record.tid() as u32);

                //Only consider reads against chosen chromosome
                if chr==b"ATCC_10987_contig_1" {

                    let cig = record.cigar();
                    let reg = Region {
                        start: cig.pos(),
                        end: cig.end_pos()
                    };
                    list_frag.push(reg);

                    //Note: unfair to randomize positions of mate
                    //we can just get the first read!
                }

            }

        } else {
            //Process last cell
            process_cell(
                &mut rng,
                last_cell_id.as_slice(),
                &mut list_frag
            );
        }

    }

}




