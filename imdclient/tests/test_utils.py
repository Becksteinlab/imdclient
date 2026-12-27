# tests/test_utils.py
import socket
import threading
import time

import pytest
from imdclient.utils import parse_host_port, read_into_buf


@pytest.mark.parametrize(
    "server_address,host_port",
    [
        ("imd://localhost:8888", ("localhost", 8888)),
        ("imd://example.com:12345", ("example.com", 12345)),
    ],
)
def test_parse_host_port_valid(server_address, host_port):
    assert parse_host_port(server_address) == host_port


@pytest.mark.parametrize(
    "server_address",
    [
        "",  # empty
        "http://localhost:80",  # wrong protocol prefix
        "imd://",  # missing host and port
        "imd://localhost:",  # missing port
        "imd://:8080",  # missing host
        "imd://host:notaport",  # port not integer
        "imd://host:80:90",  # too many segments
    ],
)
def test_parse_host_port_invalid(server_address):
    with pytest.raises(ValueError):
        parse_host_port(server_address)


def test_read_into_buf_fragmented_across_poll_slice():
    left, right = socket.socketpair()
    try:
        left.settimeout(2.0)

        def _send_chunks():
            time.sleep(0.05)
            right.sendall(b"abcd")
            time.sleep(0.15)
            right.sendall(b"efgh")

        sender = threading.Thread(target=_send_chunks, daemon=True)
        sender.start()
        buf = bytearray(8)
        read_into_buf(left, buf)
        sender.join(timeout=2.0)

        assert bytes(buf) == b"abcdefgh"
        assert left.gettimeout() == 2.0
    finally:
        left.close()
        right.close()


def test_read_into_buf_raises_timeout_after_deadline():
    left, right = socket.socketpair()
    try:
        left.settimeout(0.3)
        buf = bytearray(8)
        t0 = time.monotonic()
        with pytest.raises(TimeoutError):
            read_into_buf(left, buf)
        elapsed = time.monotonic() - t0
        assert 0.25 <= elapsed < 1.0
        assert left.gettimeout() == 0.3
    finally:
        left.close()
        right.close()


def test_read_into_buf_wakes_on_concurrent_shutdown_close():
    left, right = socket.socketpair()
    try:
        left.settimeout(30.0)

        def _close_later():
            time.sleep(0.05)
            try:
                left.shutdown(socket.SHUT_RDWR)
            except OSError:
                pass
            left.close()

        closer = threading.Thread(target=_close_later, daemon=True)
        closer.start()
        buf = bytearray(8)
        t0 = time.monotonic()
        with pytest.raises(OSError):
            read_into_buf(left, buf)
        elapsed = time.monotonic() - t0
        closer.join(timeout=2.0)
        assert elapsed < 1.0
    finally:
        try:
            left.close()
        except OSError:
            pass
        right.close()
