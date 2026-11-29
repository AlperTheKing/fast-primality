# summary of the HW lines printed by bin/a4v2-hw (one per a4_decide that reached the allocation)
/^HW / {
    for (i = 2; i <= NF; i++) { split($i, a, "="); v[a[1]] = a[2] + 0 }
    n++
    if (v["hm"] > mhm) mhm = v["hm"]
    if (v["hp"] > mhp) mhp = v["hp"]
    if (v["ns"] > mns) mns = v["ns"]
    if (v["nt"] > mnt) mnt = v["nt"]
    if (v["ns"] > v["hm"]) bad_ns++
    if (v["nt"] > v["hp"]) bad_nt++
    if (v["sa_len"] > msa) msa = v["sa_len"]
    if (v["ta_len"] > mta) mta = v["ta_len"]
    if (v["pool_cap"] > 0) {
        r = v["pool_max"] / v["pool_cap"]; if (r > mr) mr = r
        sl = v["pool_cap"] - v["pool_max"]; if (minsl == "" || sl < minsl) minsl = sl
    }
    s2 = v["nslot"] - v["slot_used"]; if (mins2 == "" || s2 < mins2) mins2 = s2
    if (v["slot_used"] > v["nslot"]) bad_slot++
    if (v["nslot"] > 0) { r2 = v["slot_used"] / v["nslot"]; if (r2 > mr2) mr2 = r2 }
    if (v["s5_max"] > ms5) ms5 = v["s5_max"]
    if (v["s5_max"] > v["s5_cap"]) bad_s5++
    if (v["tscr_max"] > mts) mts = v["tscr_max"]
    if (v["tscr_max"] > v["tscr_cap"]) bad_ts++
}
END {
    printf "decisions=%d max_hm=%d max_hp=%d max_ns=%d max_nt=%d max_sa_len=%d max_ta_len=%d pool_max/cap<=%.4f min_pool_slack_residues=%s slot_used/nslot<=%.4f min_slot_slack=%s s5_max=%d(of 18) tscr_max=%d(of 54) violations: ns>hm %d nt>hp %d slot %d s5 %d tscr %d\n",
        n, mhm, mhp, mns, mnt, msa, mta, mr, minsl, mr2, mins2, ms5, mts, bad_ns + 0, bad_nt + 0, bad_slot + 0, bad_s5 + 0, bad_ts + 0
}
