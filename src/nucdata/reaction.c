// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/**
 * @file reaction.c
 * @brief Reaction classification, neutron yield, and nu-bar evaluation
 *
 * Data-level functions that classify reactions by MT number,
 * evaluate neutron yields from the TYR field, and look up
 * average fission neutron multiplicity.
 */

#include "nuclear_internal.h"

/* ============================================================================
 * REACTION CLASSIFICATION
 * ============================================================================ */

alea_nuc_reaction_class_t alea_nuc_reaction_classify(int mt) {
    /* Elastic */
    if (mt == 2) return ALEA_NUC_RXN_SCATTER;

    /* Inelastic levels and continuum */
    if (mt >= 51 && mt <= 91) return ALEA_NUC_RXN_SCATTER;

    /* Fission */
    if (mt == 18 || mt == 19 || mt == 20 || mt == 21 || mt == 38)
        return ALEA_NUC_RXN_MULTIPLY;

    /* (n,Xn) reactions — produce multiple neutrons */
    if (mt == 16) return ALEA_NUC_RXN_MULTIPLY;  /* (n,2n) */
    if (mt == 17) return ALEA_NUC_RXN_MULTIPLY;  /* (n,3n) */
    if (mt == 24) return ALEA_NUC_RXN_MULTIPLY;  /* (n,2nα) */
    if (mt == 25) return ALEA_NUC_RXN_MULTIPLY;  /* (n,3nα) */
    if (mt == 37) return ALEA_NUC_RXN_MULTIPLY;  /* (n,4n) */

    /* (n,nX) reactions — one neutron out plus charged particle */
    if (mt == 22) return ALEA_NUC_RXN_SCATTER;   /* (n,nα) */
    if (mt == 23) return ALEA_NUC_RXN_SCATTER;   /* (n,n3α) */
    if (mt == 28) return ALEA_NUC_RXN_SCATTER;   /* (n,np) */
    if (mt == 29) return ALEA_NUC_RXN_SCATTER;   /* (n,n2α) */
    if (mt == 30) return ALEA_NUC_RXN_MULTIPLY;   /* (n,2n2α) — 2 neutrons */
    if (mt == 32) return ALEA_NUC_RXN_SCATTER;   /* (n,nd) */
    if (mt == 33) return ALEA_NUC_RXN_SCATTER;   /* (n,nt) */
    if (mt == 34) return ALEA_NUC_RXN_SCATTER;   /* (n,nHe3) */
    if (mt == 35) return ALEA_NUC_RXN_SCATTER;   /* (n,nd2α) */
    if (mt == 36) return ALEA_NUC_RXN_SCATTER;   /* (n,nt2α) */

    /* Capture and charged-particle production — absorption */
    if (mt == 102) return ALEA_NUC_RXN_ABSORPTION; /* (n,γ) */
    if (mt >= 103 && mt <= 107) return ALEA_NUC_RXN_ABSORPTION; /* (n,p)/(n,d)/(n,t)/(n,He3)/(n,α) */
    if (mt == 108) return ALEA_NUC_RXN_ABSORPTION; /* (n,2α) */
    if (mt == 111) return ALEA_NUC_RXN_ABSORPTION; /* (n,2p) */
    if (mt == 112) return ALEA_NUC_RXN_ABSORPTION; /* (n,pα) */

    /* Default: absorption (safe for neutron balance) */
    return ALEA_NUC_RXN_ABSORPTION;
}

/**
 * Evaluate tabulated yield from XSS at the given locator.
 * Format: NR, NBT[NR], INT[NR], NE, E[NE], Y[NE]
 */
static double eval_tabulated_yield(const alea_nuc_nuclide_t* nuc, int loc, double energy) {
    const alea_nuc_ace_table_t* t = &nuc->raw;
    if (loc <= 0 || loc > t->xss_length) return 1.0;

    int nr = xss_int(t, loc);
    /* Bound nr against the remaining space *before* forming loc + 2*nr, so the
     * multiply cannot overflow int and wrap past the check. */
    if (nr < 0 || nr > (t->xss_length - loc) / 2) return 1.0;
    int base = loc + 2 * nr; /* skip NBT/INT pairs */
    /* base is the index of NE, read below — it must be a valid index, not one
     * past the end (the old `> xss_length` allowed base == xss_length). */
    if (base >= t->xss_length) return 1.0;

    int ne = xss_int(t, base + 1);
    /* Likewise bound ne before forming base + 1 + 2*ne. */
    if (ne <= 0 || ne > (t->xss_length - base - 1) / 2) return 1.0;

    const double* egrid = &t->xss[base];     /* NE, E[0..NE-1] */
    const double* evals = &t->xss[base + ne]; /* Y[0..NE-1] */

    if (energy <= egrid[1]) return evals[1];
    if (energy >= egrid[ne]) return evals[ne];
    int ie = alea_nuc_energy_lookup(egrid + 1, ne, energy, NULL);
    if (ie < 0) return 1.0;
    int interpolation = 2;
    int upper_point = ie + 2;
    for (int r = 0; r < nr; r++) {
        int breakpoint = xss_int(t, loc + 1 + r);
        int code = xss_int(t, loc + 1 + nr + r);
        if (breakpoint < 2 || breakpoint > ne || code < 1 || code > 5)
            return 1.0;
        if (upper_point <= breakpoint) {
            interpolation = code;
            break;
        }
    }
    double result = 1.0;
    if (alea_nuc_interp_pair(egrid[ie + 1], egrid[ie + 2],
                             evals[ie + 1], evals[ie + 2], energy,
                             interpolation, &result) != ALEA_OK)
        return 1.0;
    return result;
}

/* Collapse must reject bad TYR data instead of accepting the historical
 * one-neutron fallback of alea_nuc_reaction_yield. Read the selected reaction
 * directly and leave the borrowed ACE table (including decode flags) intact. */
alea_error_t alea_nuc_mg_yield(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_reaction_t* reaction, double energy, double* yield,
    double* next_knot) {
    if (!isfinite(energy) || reaction->ty == INT_MIN) return ALEA_ERR_INVALID_ARG;
    int ty = abs(reaction->ty);
    if (next_knot) *next_knot = INFINITY;
    if (ty <= 4) {
        *yield = ty;
        return ALEA_OK;
    }
    if (ty <= 100) return ALEA_ERR_UNSUPPORTED;

    /* TYR=101 references the first word of the one-based DLW block. */
    const alea_nuc_ace_table_t* raw = &nuc->raw;
    int base = raw->jxs[10];
    if (!raw->xss || base < 1 || base > raw->xss_length ||
        ty-101 > raw->xss_length-base) return ALEA_ERR_INVALID_ARG;
    int offset = (base-1) + (ty-101);
    int available = raw->xss_length - offset;
    const double* table = raw->xss + offset;
    if (available < 4 || !(table[0] >= 0 && table[0] <= (available-4)/2) ||
        table[0] != trunc(table[0])) return ALEA_ERR_INVALID_ARG;
    int nr = (int)table[0];
    const double* nbt = table + 1;
    const double* codes = nbt + nr;
    double count = codes[nr];
    if (!(count >= 1 && count <= (available-2-2*nr)/2) || count != trunc(count))
        return ALEA_ERR_INVALID_ARG;
    int n = (int)count;
    const double* x = codes + nr + 1;
    const double* y = x + n;
    for (int j = 0; j < nr; ++j) {
        if (!(nbt[j] > (j ? nbt[j-1] : 1) && nbt[j] <= n) ||
            nbt[j] != trunc(nbt[j]) || !(codes[j] >= 1 && codes[j] <= 5) ||
            codes[j] != trunc(codes[j])) return ALEA_ERR_INVALID_ARG;
    }
    if (nr && nbt[nr-1] != n) return ALEA_ERR_INVALID_ARG;

    int region = 0, upper = 0, code = 2;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(x[i]) || x[i] < 0 || !isfinite(y[i]) || y[i] < 0 ||
            (i && x[i] <= x[i-1])) return ALEA_ERR_INVALID_ARG;
        if (i) {
            if (nr && i+1 > nbt[region]) ++region;
            int interpolation = nr ? (int)codes[region] : 2;
            if (((interpolation == 3 || interpolation == 5) && x[i-1] == 0) ||
                (interpolation >= 4 && (y[i-1] == 0 || y[i] == 0)))
                return ALEA_ERR_INVALID_ARG;
            if (x[i-1] <= energy && energy < x[i]) code = interpolation;
        }
        if (x[i] <= energy) upper = i+1;
    }
    if (next_knot && upper < n) *next_knot = x[upper];
    if (!upper || upper == n) {
        *yield = y[upper ? n-1 : 0];
        return ALEA_OK;
    }

    /* The excess source max(yield-1,0) has an extra corner at unit yield. */
    double a = y[upper-1], b = y[upper], lo = x[upper-1], hi = x[upper];
    if (next_knot && code != 1 && ((a < 1 && b > 1) || (a > 1 && b < 1))) {
        double f = code >= 4 ? -log(a)/(log(b)-log(a)) : (1-a)/(b-a);
        double crossing = code == 3 || code == 5
            ? exp(log(lo) + f*(log(hi)-log(lo))) : lo + f*(hi-lo);
        if (crossing > energy && crossing < hi) *next_knot = crossing;
    }
    alea_error_t error = alea_nuc_interp_pair(lo, hi, a, b, energy, code, yield);
    if (error != ALEA_OK) return error;
    return isfinite(*yield) && *yield >= 0 ? ALEA_OK : ALEA_ERR_INVALID_ARG;
}

double alea_nuc_reaction_yield(const alea_nuc_nuclide_t* nuc, int mt, double energy) {
    if (!nuc) return 0.0;

    /* Find the reaction via O(1) MT table */
    const alea_nuc_reaction_t* r = NULL;
    if (nuc->mt_to_rxn && mt >= 0 && mt < ALEA_NUC_MT_TABLE_SIZE) {
        int idx = nuc->mt_to_rxn[mt];
        if (idx >= 0) r = &nuc->reactions[idx];
    } else {
        for (int i = 0; i < nuc->n_reactions; i++) {
            if (nuc->reactions[i].mt == mt) { r = &nuc->reactions[i]; break; }
        }
    }

    if (r) {

        int ty = r->ty;
        if (ty == 0) return 0.0; /* absorption */

        if (ty == INT_MIN) return 0.0;
        int abs_ty = abs(ty);

        /* TYR=19: fission, emit the prompt component at collision time. */
        if (abs_ty == 19) return alea_nuc_prompt_nu_bar(nuc, energy);

        /* |TYR| = 1-4: fixed integer yield */
        if (abs_ty >= 1 && abs_ty <= 4) return (double)abs_ty;

        /* |TYR| > 100: locator to tabulated yield in DLW block. */
        if (abs_ty > 100) {
            int dlw_base = nuc->raw.jxs[10]; /* JXS[11] */
            int yield_loc = xss_relative_loc(&nuc->raw, dlw_base, abs_ty - 100);
            if (yield_loc > 0)
                return eval_tabulated_yield(nuc, yield_loc, energy);
        }

        return 1.0; /* fallback */
    }

    /* Reaction not in table — use MT classification */
    if (mt == 2) return 1.0;
    if (mt >= 51 && mt <= 91) return 1.0;

    alea_nuc_reaction_class_t cls = alea_nuc_reaction_classify(mt);
    if (cls == ALEA_NUC_RXN_ABSORPTION) return 0.0;
    if (cls == ALEA_NUC_RXN_SCATTER) return 1.0;

    /* Fission without nubar data */
    if (mt == 18 || mt == 19 || mt == 20 || mt == 21 || mt == 38)
        return alea_nuc_prompt_nu_bar(nuc, energy);

    /* (n,2n), (n,3n), (n,4n) */
    if (mt == 16) return 2.0;
    if (mt == 17) return 3.0;
    if (mt == 37) return 4.0;

    return 1.0;
}

/**
 * Evaluate ν̄ at given energy.
 */
static double evaluate_nu_bar(const alea_nuc_nu_bar_t* nu, double energy) {
    if (!nu) return 0.0;

    if (nu->type == ALEA_NUC_NU_POLYNOMIAL) {
        double result = 0.0;
        double En = 1.0;
        for (int i = 0; i < nu->n_coeffs; i++) {
            result += nu->coeffs[i] * En;
            En *= energy;
        }
        return result;
    }

    if (nu->type == ALEA_NUC_NU_TABULAR && nu->n_energies > 0) {
        double result = 0.0;
        if (alea_nuc_interp_eval(nu->energy, nu->nu, nu->n_energies,
                                 nu->nbt, nu->interp, nu->n_regions,
                                 energy, &result) == ALEA_OK)
            return result;
    }

    return 0.0;
}

double alea_nuc_nu_bar(const alea_nuc_nuclide_t* nuc, double energy) {
    if (!nuc || !nuc->fission) return 0.0;
    const alea_nuc_nu_bar_t* nu = nuc->fission->total;
    if (!nu) nu = nuc->fission->prompt;
    return evaluate_nu_bar(nu, energy);
}

double alea_nuc_prompt_nu_bar(const alea_nuc_nuclide_t* nuc, double energy) {
    if (!nuc || !nuc->fission) return 0.0;
    const alea_nuc_nu_bar_t* nu = nuc->fission->prompt;
    if (!nu) nu = nuc->fission->total;
    return evaluate_nu_bar(nu, energy);
}

double alea_nuc_delayed_nu_bar(const alea_nuc_nuclide_t* nuc, double energy) {
    if (!nuc || !nuc->fission) return 0.0;
    return evaluate_nu_bar(nuc->fission->delayed, energy);
}
