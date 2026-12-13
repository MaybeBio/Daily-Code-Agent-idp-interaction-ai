"""Find disconnected histogram support and duplicate synthetic bias records."""


def connected_windows(occupied_bins):
    reached = {0}
    pending = [0]
    while pending:
        current = pending.pop()
        for index, values in enumerate(occupied_bins):
            if index not in reached and occupied_bins[current] & values:
                reached.add(index)
                pending.append(index)
    return reached


def duplicates(records):
    seen, repeated = set(), set()
    for walker, time in records:
        key = (walker, time)
        if key in seen:
            repeated.add(key)
        seen.add(key)
    return repeated


def main():
    disconnected = [{0, 1}, {1, 2}, {3, 4}]
    bridged = [{0, 1}, {1, 2, 3}, {3, 4}]
    assert connected_windows(disconnected) == {0, 1}
    assert connected_windows(bridged) == {0, 1, 2}
    records = [("w0", 1), ("w1", 1), ("w0", 2), ("w0", 2)]
    assert duplicates(records) == {("w0", 2)}
    print("Disconnected observed support: windows [0, 1] reachable from 0; window 2 unsupported relative to 0")
    print("Bridged support: all three windows reachable; strength of overlap still needs assessment")
    print("Toy one-record-per-walker schedule: duplicate (w0, 2); distinct walkers at time 1 are expected")


if __name__ == "__main__":
    main()
