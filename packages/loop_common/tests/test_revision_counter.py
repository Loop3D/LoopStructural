from concurrent.futures import ThreadPoolExecutor

from loop_common._revision_counter import (
    bump_revision,
    current_epoch,
    next_revision,
    publish_epoch,
)


def test_two_calls_give_increasing_numbers():
    first = bump_revision()
    second = bump_revision()
    assert second > first


def test_current_epoch_equals_last_result():
    last = bump_revision()
    assert current_epoch() == last


def test_threads_give_unique_numbers():
    with ThreadPoolExecutor(max_workers=4) as pool:
        batches = list(pool.map(lambda _: [bump_revision() for _ in range(1000)], range(4)))
    numbers = [value for batch in batches for value in batch]
    assert len(numbers) == 4000
    assert len(set(numbers)) == 4000


def test_publish_epoch_takes_max():
    top = next_revision()
    publish_epoch(top)
    publish_epoch(top - 1)
    assert current_epoch() >= top


def test_epoch_never_decreases_under_threads():
    def work(_):
        seen = current_epoch()
        for _ in range(1000):
            publish_epoch(next_revision())
            now = current_epoch()
            assert now >= seen
            seen = now

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(work, range(4)))
