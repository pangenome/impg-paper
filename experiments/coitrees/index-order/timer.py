# Profiling only, never committed: print the seconds spent in serialize_with_forest_map at both call sites in
# src/main.rs ("[serialize-timer]"), and, if the fix is present, the seconds spent selecting and sorting the
# trees in src/impg.rs ("[sort-timer]"). Usage: python3 timer.py IMPG_DIR
import sys
d = sys.argv[1]
p = f"{d}/src/main.rs"; s = open(p).read()
for a in ("                impg.serialize_with_forest_map(&mut writer)?;\n", "    impg.serialize_with_forest_map(&mut writer)?;\n\n    Ok(impg)"):
    if s.count(a) != 1:
        raise SystemExit(f"anchor found {s.count(a)} times in main.rs: {a!r}")
    ind = a[: len(a) - len(a.lstrip())]
    t = f'{ind}let t_ser = std::time::Instant::now();\n{ind}impg.serialize_with_forest_map(&mut writer)?;\n{ind}eprintln!("[serialize-timer]\\t{{:.6}}", t_ser.elapsed().as_secs_f64());\n'
    s = s.replace(a, t + a[a.index("?;\n") + 3:])
open(p, "w").write(s)
p = f"{d}/src/impg.rs"; s = open(p).read()
a = "        let mut own: Vec<_> = trees\n"
b = "        own.sort_unstable_by_key(|(&key, _)| key);\n"
if s.count(a) == 1 and s.count(b) == 1:
    s = s.replace(a, "        let t_sort = std::time::Instant::now();\n" + a)
    s = s.replace(b, b + '        eprintln!("[sort-timer]\\t{:.9}\\t{}", t_sort.elapsed().as_secs_f64(), own.len());\n')
    print("sort timer added")
open(p, "w").write(s)
print(f"timers added in {d}")
