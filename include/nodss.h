/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS: Receive-only single-capture Joint 4G LTE + 5G NR Rel-16 DSS
 * Coexistence & 5G NR Vector Signal Analyzer for bare ESP32-S3.
 * Zero heap in DSP, 0 B static .bss, zero PII (no PLMN/TAC/CellID/RNTI). */
#ifndef NODSS_H
#define NODSS_H

#include "novsa.h"

#ifdef __cplusplus
extern "C" {
#endif

#define NODSS_RX_ONLY        1
#define NODSS_VERSION        "1.0.2"
#define NODSS_FS_16M         16000000.0
#define NODSS_FS_30M         30720000.0
#define NODSS_FS_40M         40000000.0
#define NODSS_NR_PSS_TONES   127
#define NODSS_NR_SSB_TONES   240
#define NODSS_NR_POLAR_N     512
#define NODSS_NR_PBCH_K      56
#define NODSS_NR_PBCH_E      864
#define NODSS_NR_REF_FLOATS  (3 * 2 * 1024)
#define NODSS_NR_DEC_FLOATS  (9 * 1024)
#define NODSS_HALF_FRAME_16M 80000.0
#define NODSS_MBSFN_DROP_MIN 6.0f
#define NODSS_CLOCK_PPM_MAX  0.15f
#define NODSS_ALIGN_US_MAX   2.5f

typedef struct {
	bool         ok;              /* SSS passed */
	bool         mib_ok;          /* PBCH Polar + CRC-24C passed */
	int          pci;             /* 0..1007 */
	int          nid1;            /* 0..335 */
	int          nid2;            /* 0..2 */
	int          ssb_idx;         /* Case A beam 0..3 (FR1 15 kHz) */
	int          sfn;             /* 0..1023 */
	int          half_frame;      /* 0 or 1 */
	int          k_ssb;           /* 0..31 */
	int          scs_common;      /* 15 or 30 kHz */
	int          coreset0;        /* 0..15 */
	int          ss0;             /* 0..15 */
	int          dmrs_pos;        /* 2 or 3 */
	bool         barred;
	uint8_t      ss0_ctrl_sym;    /* TS 38.213 v16 Table 13-11: 0 or 2 */
	uint8_t      ss0_slot_a;      /* first candidate Type0 slot mod 10 */
	uint8_t      ss0_slot_b;      /* second candidate Type0 slot mod 10 */
	float        cfo_hz;          /* total CFO relative to nr_off_hz */
	float        cfo_ppm;
	float        dmrs_cfo_res_hz; /* residual CFO from PBCH DMRS sym1->sym3 */
	double       ssb_start_16m;   /* refined PSS useful start in 16 MS/s words */
	double       frame_start_16m; /* implied 5 ms half-frame boundary in 16 MS/s */
	float        pss_metric;
	float        sss_metric;
	float        ss_rsrp_db;
	float        ss_sinr_db;
	float        pbch_evm_pct;
	uint16_t     pbch_const_n;
	novsa_iq12_t pbch_const[NOVSA_CONST_MAX];
} nodss_nr_vsa_t;

typedef struct {
	uint32_t       carrier_khz;
	float          nr_off_hz;
	novsa_cell_t   lte;
	nodss_nr_vsa_t nr;
	bool           both_mib_ok;
	bool           half_frame_match;
	int            sfn_delta;     /* wrapped (nr.sfn - lte.sfn) in [-512, 511] */
	float          delta_cfo_hz;  /* nr.cfo_hz - lte.cfo_hz */
	float          delta_cfo_ppm;
	float          delta_frame_us;/* nr - lte wrapped in [-2500, +2500] us */
	bool           shared_clock;  /* |delta_cfo_ppm| <= 0.15 */
	bool           frame_aligned; /* |delta_frame_us| <= 2.5 */
	bool           timing_freq_compatible;
	bool           dss_compatible;/* timing/frequency plus verified frame identity */
	bool           mbsfn_expected;/* ss0_ctrl_sym == 2 (Rel-16 DSS hint) */
} nodss_coexist_t;

typedef struct {
	bool    ok;
	int     sf;
	int     cfi;
	bool    cfi_ok;
	bool    fdd_ctrl_sf;       /* sf in {0, 4, 5, 9} */
	bool    is_mbsfn;          /* non-ctrl sf with CRS blanking in l=4,7,11 */
	double  sym0_pos_40m;      /* refined LTE sym 0 start in 40 MS/s samples */
	float   crs_pwr_sym0;
	float   crs_pwr_data;
	float   crs_sinr_sym0_db;
	float   crs_sinr_data_db;
	float   crs_coh_ratio;     /* data/sym0 coherent CRS ratio */
	float   mbsfn_drop_db;     /* 10*log10(sym0 / data) */
	float   sym_nr_db[NOVSA_SYMS];
	float   sym_outer_db[NOVSA_SYMS];
	float   nr_excess_data_db; /* mean(sym_nr - sym_outer) over l=2..13 */
} nodss_sf_dss_t;

typedef struct {
	nodss_coexist_t coexist;
	nodss_sf_dss_t  sf[10];
	uint16_t        sf_valid_mask;
	uint16_t        mbsfn_mask;
	int             mbsfn_count;
	float           fdd_ctrl_max_drop_db;
	float           mbsfn_min_drop_db;
} nodss_frame_summary_t;

typedef struct {
	bool       ready;
	novsa_ws_t lte_ws;
	float      nr_pss_ref[NODSS_NR_REF_FLOATS];
	float      nr_dec_work[NODSS_NR_DEC_FLOATS];
	float      nr_search_work[5 * 1024];
	int8_t     nr_pss_x0[NODSS_NR_PSS_TONES];
	int8_t     nr_sss_x0[NODSS_NR_PSS_TONES];
	int8_t     nr_sss_x1[NODSS_NR_PSS_TONES];
	float      nr_ssb_y[3 * 2 * NODSS_NR_SSB_TONES];
	float      nr_dmrs_hr[60];
	float      nr_dmrs_hi[60];
	float      nr_pbch_zr[432];
	float      nr_pbch_zi[432];
} nodss_ws_t;

/* Initialize workspace (LTE sinc/PSS tables + NR PSS/SSS sequences & ref FFTs). */
void nodss_ws_init(nodss_ws_t *ws);

/* Rel-16 TS 38.213 Table 13-11 lookup (FR1 15 kHz, Pattern 1). */
void nodss_ss0_rel16_map(int ss0, int ssb_idx, uint8_t *ctrl_sym_out,
			 uint8_t *slot_a_out, uint8_t *slot_b_out);

/* 5G NR 15 kHz SSB detector, Polar MIB decoder & VSA EVM/SINR analyzer. */
int  nodss_nr_vsa_16m(const uint32_t *words, int n_words, float nr_off_hz,
		      uint32_t carrier_khz, nodss_ws_t *ws, nodss_nr_vsa_t *out);

/* Joint single-capture 16 MS/s LTE+NR coexistence & alignment analyzer. */
int  nodss_coexist_16m(const uint32_t *words, int n_words, uint32_t carrier_khz,
		       float nr_off_hz, nodss_ws_t *ws, nodss_coexist_t *out);

/* 40 MS/s single-subframe MBSFN CRS-blanking & NR PRB overlap analyzer. */
int  nodss_analyze_sf_40m(nodss_ws_t *ws, const int16_t *iq40, int n_samp,
			  const novsa_cell_t *lte, int sf, double lead_40m,
			  float nr_off_hz, nodss_sf_dss_t *out);

/* Roll up 10 subframes (SF 0..9) into frame summary. */
void nodss_summarize_frame(nodss_frame_summary_t *sum);

/* Emit strict zero-PII RFC-8259 JSON summary. */
int  nodss_format_json(const nodss_frame_summary_t *sum, char *buf, int max_len);

#ifdef __cplusplus
}
#endif

#endif /* NODSS_H */
