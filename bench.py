import os
import platform
import random
import sys
import tempfile
import time
from itertools import combinations

from main import process_directory, solve_board, solve_text


def brute_force_solve(r_cnt: int, c_cnt: int, total_m: int, grid: list[str]) -> tuple[int, int]:
    """Exact brute-force reference oracle for small boards (U <= 20)."""
    unknowns: list[tuple[int, int]] = []
    clues: list[tuple[list[int], int]] = []
    u_map: dict[tuple[int, int], int] = {}

    for r in range(r_cnt):
        for c in range(c_cnt):
            if grid[r][c] == "?":
                u_map[(r, c)] = len(unknowns)
                unknowns.append((r, c))

    u_cnt = len(unknowns)
    if u_cnt == 0:
        return 0, 0

    for r in range(r_cnt):
        for c in range(c_cnt):
            if grid[r][c] != "?":
                target = int(grid[r][c])
                nbrs = []
                for dr in (-1, 0, 1):
                    for dc in (-1, 0, 1):
                        if dr == 0 and dc == 0:
                            continue
                        nr, nc = r + dr, c + dc
                        if (nr, nc) in u_map:
                            nbrs.append(u_map[(nr, nc)])
                clues.append((nbrs, target))

    or_mask = 0
    and_mask = (1 << u_cnt) - 1
    found = 0

    for mine_indices in combinations(range(u_cnt), total_m):
        assign = [0] * u_cnt
        mask = 0
        for idx in mine_indices:
            assign[idx] = 1
            mask |= 1 << idx
        ok = True
        for nbrs, target in clues:
            if sum(assign[idx] for idx in nbrs) != target:
                ok = False
                break
        if ok:
            found += 1
            or_mask |= mask
            and_mask &= mask

    if found == 0:
        return 0, 0
    return and_mask.bit_count(), ((1 << u_cnt) - 1 & ~or_mask).bit_count()


def gen_random_board(rng: random.Random, r_cnt: int, c_cnt: int, mine_prob: float, reveal_prob: float):
    cells = [(r, c) for r in range(r_cnt) for c in range(c_cnt)]
    m_cnt = max(0, min(len(cells) - 1, int(round(len(cells) * mine_prob))))
    mine_set = set(rng.sample(cells, m_cnt))

    grid_rows: list[str] = []
    hidden_mines = 0
    for r in range(r_cnt):
        row_chars = []
        for c in range(c_cnt):
            if (r, c) in mine_set:
                row_chars.append("?")
                hidden_mines += 1
            elif rng.random() < reveal_prob:
                adj = sum(
                    1
                    for dr in (-1, 0, 1)
                    for dc in (-1, 0, 1)
                    if (dr != 0 or dc != 0) and (r + dr, c + dc) in mine_set
                )
                row_chars.append(str(adj))
            else:
                row_chars.append("?")
        grid_rows.append("".join(row_chars))
    return r_cnt, c_cnt, hidden_mines, grid_rows


def test_official_and_edge_cases() -> None:
    sample_input = "2\n2 3 2\n2??\n2?2\n2 3 1\n1?1\n111\n"
    sample_out = solve_text(sample_input)
    assert sample_out == "2 1\n1 0\n", f"Sample mismatch: {sample_out!r}"

    # Edge cases checked against brute-force
    edge_boards = [
        (2, 2, 0, ["??", "??"]),
        (2, 2, 4, ["??", "??"]),
        (2, 2, 2, ["??", "??"]),
        (2, 2, 0, ["00", "00"]),
        (3, 3, 2, ["1??", "???", "??1"]),
        (3, 4, 3, ["1???", "?2?0", "???0"]),
        (3, 4, 4, ["1???", "?2?0", "???0"]),
        (3, 4, 1, ["1???", "?2?0", "???0"]),
    ]
    for r_cnt, c_cnt, m_cnt, grid in edge_boards:
        got = solve_board(r_cnt, c_cnt, m_cnt, grid)
        exp = brute_force_solve(r_cnt, c_cnt, m_cnt, grid)
        assert got == exp, f"Edge mismatch {grid} M={m_cnt}: got={got}, exp={exp}"

    # 1000 randomized small boards verified against brute-force oracle
    rng = random.Random(20261219)
    for idx in range(1000):
        r_cnt = rng.randint(2, 5)
        c_cnt = rng.randint(2, 5)
        if r_cnt * c_cnt > 18:
            c_cnt = 3
        mine_p = rng.choice([0.1, 0.25, 0.4, 0.6])
        rev_p = rng.choice([0.15, 0.35, 0.55, 0.75])
        r, c, m, grid = gen_random_board(rng, r_cnt, c_cnt, mine_p, rev_p)
        got = solve_board(r, c, m, grid)
        exp = brute_force_solve(r, c, m, grid)
        assert got == exp, f"Random case #{idx} failed: R={r}, C={c}, M={m}, grid={grid}, got={got}, exp={exp}"

    # Verify batch directory mode (/input/<id>.in -> /output/<id>.out)
    with tempfile.TemporaryDirectory() as tmpdir:
        in_dir = os.path.join(tmpdir, "input")
        out_dir = os.path.join(tmpdir, "output")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "sample.in"), "w", encoding="utf-8") as f:
            f.write(sample_input)
        assert process_directory(in_dir, out_dir) is True
        with open(os.path.join(out_dir, "sample.out"), "r", encoding="utf-8") as f:
            assert f.read() == "2 1\n1 0\n"

    print("Correctness checks passed: official sample + batch dir mode + 8 edge cases + 1000 random brute-force checks.")


def run_stress_benchmark() -> None:
    rng = random.Random(424242)
    configs = [
        ("12x12 T=32 (dense reveal 60%, 20% mines)", 32, 12, 12, 0.20, 0.60, 20),
        ("12x12 T=32 (medium reveal 40%, 20% mines)", 32, 12, 12, 0.20, 0.40, 20),
        ("12x12 T=32 (ambiguous reveal 35%, 35% mines)", 32, 12, 12, 0.35, 0.35, 10),
        ("12x12 T=32 (sparse reveal 20%, 15% mines)", 32, 12, 12, 0.15, 0.20, 20),
        ("12x12 T=32 (high-mine reveal 50%, 40% mines)", 32, 12, 12, 0.40, 0.50, 20),
    ]

    for label, t_cnt, r_cnt, c_cnt, m_prob, rev_prob, repeats in configs:
        boards = [gen_random_board(rng, r_cnt, c_cnt, m_prob, rev_prob) for _ in range(t_cnt)]
        t0 = time.process_time()
        w0 = time.perf_counter()
        results = []
        for _ in range(repeats):
            results = [solve_board(r, c, m, g) for r, c, m, g in boards]
        cpu_ms = (time.process_time() - t0) * 1000.0 / repeats
        wall_ms = (time.perf_counter() - w0) * 1000.0 / repeats
        total_mines = sum(x[0] for x in results)
        total_safe = sum(x[1] for x in results)
        print(
            f"{label} (x{repeats}): CPU={cpu_ms:.2f} ms, Wall={wall_ms:.2f} ms "
            f"(avg {wall_ms / t_cnt:.3f} ms/board, found mines={total_mines}, safe={total_safe})"
        )


if __name__ == "__main__":
    print(f"Python: {sys.version.split()[0]} | Machine: {platform.machine()} | Processor: {platform.processor()}")
    test_official_and_edge_cases()
    run_stress_benchmark()
