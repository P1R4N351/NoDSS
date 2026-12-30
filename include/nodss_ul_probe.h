/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS v1.1.0: opt-in SoftSIM-gated LTE + 5G NR PRACH ramp planner. */
#ifndef NODSS_UL_PROBE_H_
#define NODSS_UL_PROBE_H_

#include <stdint.h>
#include "softsim_gate.h"

typedef struct {
	int8_t   gains[3];
	uint32_t ul_khz;
	uint8_t  steps;
	bool     psram_prach_fallback;
} nodss_ul_plan_t;

int nodss_plan_nr_prach_ramp(const softsim_gate_t *g, uint32_t ul_khz,
			     bool has_flash_part, bool has_psram,
			     nodss_ul_plan_t *out);

#endif /* NODSS_UL_PROBE_H_ */
