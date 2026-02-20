#!/usr/bin/env python3
import csv
import sys

def main():
    if len(sys.argv) < 2:
        print("Usage: analyze_results.py results.csv", file=sys.stderr)
        sys.exit(1)

    input_file = sys.argv[1]

    rows = []
    fieldnames = None

    # Read all rows from results.csv
    with open(input_file, newline='') as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames
        for row in reader:
            rows.append(row)

    if fieldnames is None:
        print("No header found in input file", file=sys.stderr)
        sys.exit(1)

    # Find serial time Ts for each instance (mode=serial, P=1)
    serial_times = {}
    for row in rows:
        instance = row["instance"]
        mode = row["mode"]
        P = int(row["P"])
        t = float(row["time_seconds"])
        if mode == "serial" and P == 1:
            serial_times[instance] = t

    # Prepare output header with extra columns
    out_fields = fieldnames + ["speedup", "efficiency"]

    writer = csv.writer(sys.stdout)
    writer.writerow(out_fields)

    # Compute speedup & efficiency per row
    for row in rows:
        instance = row["instance"]
        mode = row["mode"]
        P = int(row["P"])
        t = float(row["time_seconds"])

        Ts = serial_times.get(instance, None)
        if Ts is not None and t > 0:
            speedup = Ts / t
            efficiency = speedup / P
            speedup_str = f"{speedup:.3f}"
            efficiency_str = f"{efficiency:.3f}"
        else:
            speedup_str = ""
            efficiency_str = ""

        writer.writerow([
            row["tag"],
            row["mode"],
            row["instance"],
            row["P"],
            row["best_length"],
            row["error_percent"],
            row["time_seconds"],
            speedup_str,
            efficiency_str,
        ])

if __name__ == "__main__":
    main()