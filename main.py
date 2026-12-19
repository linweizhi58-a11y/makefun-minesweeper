import os
import sys
from itertools import combinations


def _propagate(clues_dict: dict[int, int], rem_m: int, rem_u_mask: int):
    """Run iterative deterministic constraint propagation on clue bitmasks.

    Returns (status, clues_dict, rem_m, rem_u_mask, forced_mines_mask, forced_safe_mask).
    status is True if consistent, False if a contradiction is detected.
    """
    forced_mines = 0
    forced_safe = 0

    while True:
        new_mines = 0
        new_safe = 0

        rem_u = rem_u_mask.bit_count()
        if rem_m < 0 or rem_m > rem_u:
            return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
        if rem_u == 0:
            if clues_dict:
                return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
            return True, {}, 0, 0, forced_mines, forced_safe
        if rem_m == 0:
            new_safe |= rem_u_mask
        elif rem_m == rem_u:
            new_mines |= rem_u_mask

        # Single-clue checks
        if new_mines == 0 and new_safe == 0:
            for mask, target in clues_dict.items():
                cnt = mask.bit_count()
                if target < 0 or target > cnt:
                    return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
                if target == 0:
                    new_safe |= mask
                elif target == cnt:
                    new_mines |= mask

        # Pairwise subset / difference propagation when no single-clue forcing occurred
        subset_changed = False
        if new_mines == 0 and new_safe == 0 and len(clues_dict) > 1:
            clue_list = sorted(clues_dict.items(), key=lambda kv: kv[0].bit_count())
            n_clues = len(clue_list)
            for i in range(n_clues):
                m1, t1 = clue_list[i]
                if m1 == 0:
                    continue
                for j in range(i + 1, n_clues):
                    m2, t2 = clue_list[j]
                    if m2 == 0 or (m1 & m2) == 0:
                        continue
                    diff12 = m1 & ~m2
                    diff21 = m2 & ~m1
                    if diff12 == 0:
                        # m1 is a subset of m2 -> replace (m2, t2) with (m2 ^ m1, t2 - t1)
                        new_m2 = m2 ^ m1
                        new_t2 = t2 - t1
                        cnt2 = new_m2.bit_count()
                        if new_t2 < 0 or new_t2 > cnt2:
                            return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
                        clue_list[j] = (new_m2, new_t2)
                        subset_changed = True
                        if new_m2 != 0:
                            if new_t2 == 0:
                                new_safe |= new_m2
                            elif new_t2 == cnt2:
                                new_mines |= new_m2
                    elif diff21 == 0:
                        new_m1 = m1 ^ m2
                        new_t1 = t1 - t2
                        cnt1 = new_m1.bit_count()
                        if new_t1 < 0 or new_t1 > cnt1:
                            return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
                        clue_list[i] = (new_m1, new_t1)
                        m1, t1 = new_m1, new_t1
                        subset_changed = True
                        if new_m1 != 0:
                            if new_t1 == 0:
                                new_safe |= new_m1
                            elif new_t1 == cnt1:
                                new_mines |= new_m1
                        if m1 == 0:
                            break
                    else:
                        dt = t1 - t2
                        if dt == diff12.bit_count():
                            new_mines |= diff12
                            new_safe |= diff21
                        elif -dt == diff21.bit_count():
                            new_mines |= diff21
                            new_safe |= diff12

            if subset_changed:
                rebuilt: dict[int, int] = {}
                for m, t in clue_list:
                    if m == 0:
                        if t != 0:
                            return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
                        continue
                    prev = rebuilt.get(m)
                    if prev is not None and prev != t:
                        return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
                    rebuilt[m] = t
                clues_dict = rebuilt

        if (new_mines & new_safe) != 0:
            return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe

        if new_mines == 0 and new_safe == 0:
            if not subset_changed:
                break
            continue

        forced_all = new_mines | new_safe
        forced_mines |= new_mines
        forced_safe |= new_safe
        rem_m -= new_mines.bit_count()
        rem_u_mask &= ~forced_all

        next_clues: dict[int, int] = {}
        for m, t in clues_dict.items():
            m_new = m & ~forced_all
            t_new = t - (m & new_mines).bit_count()
            if t_new < 0 or t_new > m_new.bit_count():
                return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
            if m_new == 0:
                continue
            prev = next_clues.get(m_new)
            if prev is not None and prev != t_new:
                return False, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe
            next_clues[m_new] = t_new
        clues_dict = next_clues

    return True, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe


def _solve_component(
    comp_clues: list[tuple[int, int]],
    comp_vars_mask: int,
    min_w_allowed: int,
    max_w_allowed: int,
) -> tuple[int, dict[int, int], dict[int, int]]:
    """Solve one connected component via frontier DP over ordered clues.

    Returns (valid_w_mask, or_by_w, and_by_w).
    """
    n_k = comp_vars_mask.bit_count()
    if max_w_allowed > n_k:
        max_w_allowed = n_k
    if min_w_allowed < 0:
        min_w_allowed = 0
    if min_w_allowed > max_w_allowed:
        return 0, {}, {}

    # Greedy minimum-frontier clue ordering
    remaining = list(comp_clues)
    ordered: list[tuple[int, int]] = []
    seen = 0
    while remaining:
        best_idx = 0
        best_score = (10**9, 10**9, 10**9)
        m_rem = len(remaining)
        for idx in range(m_rem):
            cm, _ = remaining[idx]
            future_or = 0
            for j in range(m_rem):
                if j != idx:
                    future_or |= remaining[j][0]
            k_new = (cm & ~seen).bit_count()
            next_seen = seen | cm
            next_active = next_seen & future_or
            finished = (seen & ~next_active).bit_count()
            score = (0 if k_new <= 1 else 1, next_active.bit_count(), k_new, -finished)
            if score < best_score:
                best_score = score
                best_idx = idx
        chosen = remaining.pop(best_idx)
        ordered.append(chosen)
        seen |= chosen[0]

    m_clues = len(ordered)

    # Precompute future OR masks and per-step metadata
    future_ors = [0] * m_clues
    acc = 0
    for i in range(m_clues - 1, -1, -1):
        future_ors[i] = acc
        acc |= ordered[i][0]

    dp: dict[int, list[int]] = {0: [0, 0]}

    seen = 0
    for i in range(m_clues):
        cm, ct = ordered[i]
        future_or = future_ors[i]
        new_vars_mask = cm & ~seen
        old_vars_mask = cm & seen
        next_seen = seen | cm
        next_active_mask = next_seen & future_or
        rem_unseen = n_k - next_seen.bit_count()

        # Extract bit masks of new variables
        new_bits_list: list[int] = []
        tmp = new_vars_mask
        while tmp:
            lsb = tmp & -tmp
            new_bits_list.append(lsb)
            tmp ^= lsb
        k_new = len(new_bits_list)

        # Forward-checking constraints on future clues touched by new_vars_mask
        fwd_checks: list[tuple[int, int, int, int]] = []
        if new_vars_mask != 0:
            for j in range(i + 1, m_clues):
                cm_j, ct_j = ordered[j]
                if cm_j & new_vars_mask:
                    active_j_mask = cm_j & next_active_mask
                    max_add_j = (cm_j & ~next_seen).bit_count()
                    lo_j = ct_j - max_add_j
                    if lo_j < 0:
                        lo_j = 0
                    hi_j = ct_j
                    act_j_cnt = active_j_mask.bit_count()
                    if hi_j > act_j_cnt:
                        hi_j = act_j_cnt
                    if lo_j > hi_j:
                        return 0, {}, {}
                    fwd_checks.append((cm_j & next_active_mask, lo_j, hi_j, (cm_j & new_vars_mask).bit_count()))

        # Lazy cache for valid combinations per needed mine count in new_vars
        combos_cache: dict[int, list[tuple[int, int, tuple[int, ...]]]] = {}
        next_dp: dict[int, list[int]] = {}
        next_dp_get = next_dp.get
        has_fwd = len(fwd_checks) > 0

        for state_key, cur_pair in dp.items():
            cur_or, cur_and = cur_pair
            w = state_key & 0xFF
            active_vals = state_key >> 8

            need = ct - (active_vals & old_vars_mask).bit_count()
            if need < 0 or need > k_new:
                continue
            new_w = w + need
            if new_w > max_w_allowed or new_w + rem_unseen < min_w_allowed:
                continue

            kept_active = active_vals & next_active_mask

            if has_fwd:
                base_counts = []
                possible = True
                for cm_j, lo_j, hi_j, max_nb_j in fwd_checks:
                    bc = (kept_active & cm_j).bit_count()
                    if bc > hi_j or bc + max_nb_j < lo_j:
                        possible = False
                        break
                    base_counts.append(bc)
                if not possible:
                    continue

            combos = combos_cache.get(need)
            if combos is None:
                combos = []
                for comb in combinations(new_bits_list, need):
                    nb = 0
                    for b in comb:
                        nb |= b
                    nb_act = nb & next_active_mask
                    if has_fwd:
                        nb_cnts = tuple((nb_act & cm_j).bit_count() for cm_j, _, _, _ in fwd_checks)
                    else:
                        nb_cnts = ()
                    combos.append((nb, nb_act, nb_cnts))
                combos_cache[need] = combos

            if not has_fwd:
                for nb, nb_act, _ in combos:
                    nxt_key = ((kept_active | nb_act) << 8) | new_w
                    cand_or = cur_or | nb
                    cand_and = cur_and | nb
                    dest = next_dp_get(nxt_key)
                    if dest is None:
                        next_dp[nxt_key] = [cand_or, cand_and]
                    else:
                        dest[0] |= cand_or
                        dest[1] &= cand_and
            else:
                for nb, nb_act, nb_cnts in combos:
                    ok = True
                    for idx_f, (cm_j, lo_j, hi_j, _) in enumerate(fwd_checks):
                        tot_j = base_counts[idx_f] + nb_cnts[idx_f]
                        if tot_j < lo_j or tot_j > hi_j:
                            ok = False
                            break
                    if not ok:
                        continue
                    nxt_key = ((kept_active | nb_act) << 8) | new_w
                    cand_or = cur_or | nb
                    cand_and = cur_and | nb
                    dest = next_dp_get(nxt_key)
                    if dest is None:
                        next_dp[nxt_key] = [cand_or, cand_and]
                    else:
                        dest[0] |= cand_or
                        dest[1] &= cand_and

        if not next_dp:
            return 0, {}, {}
        dp = next_dp
        seen = next_seen

    valid_w_mask = 0
    or_by_w: dict[int, int] = {}
    and_by_w: dict[int, int] = {}
    for w_key, (or_val, and_val) in dp.items():
        w = w_key & 0xFF
        valid_w_mask |= 1 << w
        or_by_w[w] = or_val
        and_by_w[w] = and_val

    return valid_w_mask, or_by_w, and_by_w


def solve_board(r_cnt: int, c_cnt: int, total_m: int, grid: list[str]) -> tuple[int, int]:
    """Return (guaranteed_mines, guaranteed_safe) among all '?' cells."""
    unknown_idx = [-1] * (r_cnt * c_cnt)
    u_cnt = 0
    for r in range(r_cnt):
        row = grid[r]
        base = r * c_cnt
        for c in range(c_cnt):
            if row[c] == "?":
                unknown_idx[base + c] = u_cnt
                u_cnt += 1

    if u_cnt == 0:
        for r in range(r_cnt):
            row = grid[r]
            for c in range(c_cnt):
                if row[c] != "0":
                    return 0, 0
        return 0, 0
    if total_m < 0 or total_m > u_cnt:
        return 0, 0

    clues_dict: dict[int, int] = {}
    for r in range(r_cnt):
        row = grid[r]
        for c in range(c_cnt):
            ch = row[c]
            if ch != "?":
                target = ord(ch) - 48
                mask = 0
                r0 = r - 1 if r > 0 else 0
                r1 = r + 1 if r + 1 < r_cnt else r_cnt - 1
                c0 = c - 1 if c > 0 else 0
                c1 = c + 1 if c + 1 < c_cnt else c_cnt - 1
                for nr in range(r0, r1 + 1):
                    nbase = nr * c_cnt
                    for nc in range(c0, c1 + 1):
                        if nr == r and nc == c:
                            continue
                        uid = unknown_idx[nbase + nc]
                        if uid != -1:
                            mask |= 1 << uid
                if mask == 0:
                    if target != 0:
                        return 0, 0
                else:
                    prev = clues_dict.get(mask)
                    if prev is not None and prev != target:
                        return 0, 0
                    clues_dict[mask] = target

    full_u_mask = (1 << u_cnt) - 1
    ok, clues_dict, rem_m, rem_u_mask, forced_mines, forced_safe = _propagate(
        clues_dict, total_m, full_u_mask
    )
    if not ok:
        return 0, 0

    known_mines = forced_mines.bit_count()
    known_safe = forced_safe.bit_count()
    rem_u = rem_u_mask.bit_count()
    if rem_u == 0:
        return known_mines, known_safe

    # Partition remaining clues into connected components
    clue_items = list(clues_dict.items())
    constrained_mask = 0
    for cm, _ in clue_items:
        constrained_mask |= cm

    free_mask = rem_u_mask & ~constrained_mask
    f_cnt = free_mask.bit_count()

    if not clue_items:
        # Only unconstrained variables remain
        if rem_m == 0:
            return known_mines, known_safe + f_cnt
        if rem_m == f_cnt:
            return known_mines + f_cnt, known_safe
        return known_mines, known_safe

    m_clues = len(clue_items)
    visited = [False] * m_clues
    components: list[tuple[list[tuple[int, int]], int]] = []
    for i in range(m_clues):
        if visited[i]:
            continue
        visited[i] = True
        queue = [i]
        comp_clues: list[tuple[int, int]] = []
        comp_mask = 0
        head = 0
        while head < len(queue):
            idx = queue[head]
            head += 1
            cm, ct = clue_items[idx]
            comp_clues.append((cm, ct))
            comp_mask |= cm
            for j in range(m_clues):
                if not visited[j] and (clue_items[j][0] & comp_mask):
                    visited[j] = True
                    queue.append(j)
        components.append((comp_clues, comp_mask))

    # Solve smallest components first to tighten mine bounds for the largest component
    components.sort(key=lambda item: item[1].bit_count())
    k_comp = len(components)

    comp_results: list[tuple[int, int, dict[int, int], dict[int, int]]] = []
    prefix_masks = [1]  # prefix_masks[k] = bitmask of achievable sums over components 0..k-1
    full_m_mask = (1 << (rem_m + 1)) - 1

    for k_idx, (c_clues, c_mask) in enumerate(components):
        if k_idx == k_comp - 1:
            cur_p = prefix_masks[-1]
            min_prev = (cur_p & -cur_p).bit_length() - 1
            max_prev = cur_p.bit_length() - 1
            min_w = rem_m - f_cnt - max_prev
            if min_w < 0:
                min_w = 0
            max_w = rem_m - min_prev
            if max_w > c_mask.bit_count():
                max_w = c_mask.bit_count()
        else:
            min_w = 0
            max_w = min(c_mask.bit_count(), rem_m)

        w_mask, or_by_w, and_by_w = _solve_component(c_clues, c_mask, min_w, max_w)
        if w_mask == 0:
            return 0, 0
        comp_results.append((c_mask, w_mask, or_by_w, and_by_w))

        cur_p = prefix_masks[-1]
        nxt_p = 0
        tmp_w = w_mask
        while tmp_w:
            lsb = tmp_w & -tmp_w
            w_val = lsb.bit_length() - 1
            nxt_p |= cur_p << w_val
            tmp_w ^= lsb
        nxt_p &= full_m_mask
        if nxt_p == 0:
            return 0, 0
        prefix_masks.append(nxt_p)

    low_w = rem_m - f_cnt
    if low_w < 0:
        low_w = 0
    allowed_sum_mask = 0
    for s in range(low_w, rem_m + 1):
        allowed_sum_mask |= 1 << s

    global_w_set = prefix_masks[k_comp] & allowed_sum_mask
    if global_w_set == 0:
        return 0, 0

    # Backward pass to get exact globally-feasible mine counts per component
    can_finish = allowed_sum_mask
    for k_idx in range(k_comp - 1, -1, -1):
        c_mask, w_mask, or_by_w, and_by_w = comp_results[k_idx]
        prev_p = prefix_masks[k_idx]
        next_can_finish = 0
        global_or = 0
        global_and = c_mask

        tmp_w = w_mask
        while tmp_w:
            lsb = tmp_w & -tmp_w
            w_val = lsb.bit_length() - 1
            shifted = can_finish >> w_val
            if shifted & prev_p:
                next_can_finish |= shifted
                global_or |= or_by_w[w_val]
                global_and &= and_by_w[w_val]
            tmp_w ^= lsb

        if next_can_finish == 0:
            return 0, 0
        can_finish = next_can_finish & prev_p

        known_mines += global_and.bit_count()
        known_safe += (c_mask & ~global_or).bit_count()

    # Handle unconstrained cells
    if f_cnt > 0:
        if global_w_set == (1 << (rem_m - f_cnt)) if rem_m >= f_cnt else False:
            known_mines += f_cnt
        elif global_w_set == (1 << rem_m):
            known_safe += f_cnt

    return known_mines, known_safe


def solve_text(text: str) -> str:
    tokens = text.split()
    if not tokens:
        return ""
    it = iter(tokens)
    t_cnt = int(next(it))
    out_lines: list[str] = []
    for _ in range(t_cnt):
        r_cnt = int(next(it))
        c_cnt = int(next(it))
        total_m = int(next(it))
        grid = [next(it) for _ in range(r_cnt)]
        mines, safe = solve_board(r_cnt, c_cnt, total_m, grid)
        out_lines.append(f"{mines} {safe}")
    return "\n".join(out_lines) + "\n"


def process_directory(input_dir: str = "/input", output_dir: str = "/output") -> bool:
    """Process all *.in files in input_dir and write *.out files to output_dir.

    Returns True if at least one .in file was processed.
    """
    if not os.path.isdir(input_dir):
        return False
    in_files = sorted(
        f
        for f in os.listdir(input_dir)
        if f.endswith(".in") and os.path.isfile(os.path.join(input_dir, f))
    )
    if not in_files:
        return False
    os.makedirs(output_dir, exist_ok=True)
    for fname in in_files:
        in_path = os.path.join(input_dir, fname)
        out_path = os.path.join(output_dir, fname[:-3] + ".out")
        with open(in_path, "r", encoding="utf-8") as fin:
            text = fin.read()
        res = solve_text(text)
        with open(out_path, "w", encoding="utf-8", newline="\n") as fout:
            fout.write(res)
    return True


def main() -> None:
    if process_directory("/input", "/output"):
        return

    text = sys.stdin.read()
    res = solve_text(text)
    if res:
        sys.stdout.write(res)


if __name__ == "__main__":
    main()
