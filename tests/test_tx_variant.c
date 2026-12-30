/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Host verification for SoftSIM-gated RX/TX variant (synthetic dummy TLV only). */
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "softsim_gate.h"
#include "nodss_ul_probe.h"

static const char DUMMY_TLV[] =
    "0112080910101000000010"
    "021498000000000000000001"
    "032011111111111111111111111111111111"
    "042022222222222222222222222222222222"
    "050400000000";

static int g_fails;
static void chk(bool ok, const char *msg)
{
    printf("  %-56s %s\n", msg, ok ? "ok" : "FAIL");
    if (!ok) g_fails++;
}

int main(void)
{

    softsim_gate_t g = {0};
    nodss_ul_plan_t pl = {0};
    chk(nodss_plan_nr_prach_ramp(&g, 1890320U, false, true, &pl) == -EACCES, "unarmed gate rejects ramp");
    chk(softsim_gate_load_hex(&g, DUMMY_TLV, sizeof(DUMMY_TLV) - 1U) == 0, "valid dummy TLV arms gate");
    chk(nodss_plan_nr_prach_ramp(&g, 1890320U, false, false, &pl) == -ENODEV, "no flash and no PSRAM fails");
    chk(nodss_plan_nr_prach_ramp(&g, 1890320U, false, true, &pl) == 0, "PSRAM PRACH ramp planned");
    chk(pl.psram_prach_fallback && pl.gains[0] == 12 && pl.gains[2] == 17, "gains 12->15->17 with PSRAM");
    softsim_gate_clear(&g);
    chk(nodss_plan_nr_prach_ramp(&g, 1890320U, false, true, &pl) == -EACCES, "clear disarms gate");
    printf("NoDSS_TX_VARIANT_TEST fails=%d\n", g_fails);
    return g_fails ? 1 : 0;
}
