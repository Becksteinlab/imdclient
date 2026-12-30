"""Test for IMDClient functionality"""

import importlib
import logging
import os
import signal
import sys
import threading
import time
from types import SimpleNamespace
from unittest.mock import Mock

import MDAnalysis as mda
from MDAnalysisTests.datafiles import (
    COORDINATES_H5MD,
    COORDINATES_TOPOLOGY,
)
from numpy.testing import assert_allclose
import pytest

from imdclient.IMDClient import (
    IMDFrameBuffer,
    imdframe_memsize,
    IMDClient,
)
from imdclient.IMDProtocol import (
    IMDHeaderType,
    create_energy_bytes,
    create_header_bytes,
)
from .server import InThreadIMDServer
from .utils import (
    create_default_imdsinfo_v2,
    create_default_imdsinfo_v3,
)

logger = logging.getLogger("imdclient.IMDClient")
file_handler = logging.FileHandler("test.log")
formatter = logging.Formatter(
    "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
file_handler.setFormatter(formatter)
logger.addHandler(file_handler)
logger.setLevel(logging.DEBUG)

IMDENERGYKEYS = [
    "step",
    "temperature",
    "total_energy",
    "potential_energy",
    "van_der_waals_energy",
    "coulomb_energy",
    "bonds_energy",
    "angles_energy",
    "dihedrals_energy",
    "improper_dihedrals_energy",
]


class IMDClientTest:
    @pytest.fixture
    def universe(self):
        return mda.Universe(COORDINATES_TOPOLOGY, COORDINATES_H5MD)

    @pytest.fixture
    def imdsinfo(self):
        return create_default_imdsinfo_v2()

    @pytest.fixture
    def server_client(self, universe, imdsinfo):
        created = []

        def _server_client(endianness=None, **client_kwargs):
            server = InThreadIMDServer(universe.trajectory)
            if endianness is not None:
                imdsinfo.endianness = endianness
            server.set_imdsessioninfo(imdsinfo)

            n_atoms = client_kwargs.pop("n_atoms", universe.atoms.n_atoms)
            server.handshake_sequence("localhost", first_frame=False)
            client = IMDClient(
                "localhost",
                server.port,
                n_atoms,
                **client_kwargs,
            )
            server.join_accept_thread()
            created.append((server, client))
            return server, client

        yield _server_client

        # Teardown: stop clients and cleanup servers
        for server, client in created:
            try:
                client.stop()
            except Exception:
                pass
            try:
                server.cleanup()
            except Exception:
                pass

    @pytest.fixture
    def server_client_two_frame_buf(self, server_client, universe, imdsinfo):
        # Calculate the buffer size
        buffer_size = (
            imdframe_memsize(universe.trajectory.n_atoms, imdsinfo) * 2
        )
        timeout = 5  # to speed up no disconnect test
        server, client = server_client(buffer_size=buffer_size, timeout=timeout)
        yield server, client

    @pytest.fixture(params=["<", ">"])
    def server_client_endianness(self, server_client, request):
        server, client = server_client(endianness=request.param)
        yield server, client

    @pytest.fixture
    def server_client_incorrect_atoms(self, server_client, universe):
        server, client = server_client(n_atoms=universe.trajectory.n_atoms + 1)
        yield server, client

    def test_traj_unchanged(self, server_client_endianness, universe, imdsinfo):
        server, client = server_client_endianness
        server.send_frames(0, 5)
        for i in range(5):
            imdf = client.get_imdframe()
            if imdsinfo.time:
                assert_allclose(universe.trajectory[i].time, imdf.time)
                assert_allclose(universe.trajectory[i].dt, imdf.dt)
                assert_allclose(universe.trajectory[i].data["step"], imdf.step)
            if imdsinfo.box:
                assert_allclose(
                    universe.trajectory[i].triclinic_dimensions, imdf.box
                )
            if imdsinfo.positions:
                assert_allclose(
                    universe.trajectory[i].positions, imdf.positions
                )
            if imdsinfo.velocities:
                assert_allclose(
                    universe.trajectory[i].velocities, imdf.velocities
                )
            if imdsinfo.forces:
                assert_allclose(universe.trajectory[i].forces, imdf.forces)

    def test_incorrect_atom_count(
        self, server_client_incorrect_atoms, universe
    ):
        server, client = server_client_incorrect_atoms

        server.send_frame(0)

        with pytest.raises(EOFError) as exc_info:
            client.get_imdframe()

        error_msg = str(exc_info.value)
        assert (
            f"Expected n_atoms value {universe.atoms.n_atoms + 1}" in error_msg
        )
        assert f"got {universe.atoms.n_atoms}" in error_msg
        assert "Ensure you are using the correct topology file" in error_msg


class TestIMDClientV3(IMDClientTest):
    @pytest.fixture
    def imdsinfo(self):
        return create_default_imdsinfo_v3()

    def test_pause_resume_continue(self, server_client_two_frame_buf):
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        # Client's buffer is filled. client should send pause
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        # Empty buffer
        client.get_imdframe()
        # only the second call actually frees buffer memory
        client.get_imdframe()
        # client has free memory. should send resume
        server.expect_packet(IMDHeaderType.IMD_RESUME)
        server.send_frame(1)
        client.get_imdframe()

    def test_pause_resume_disconnect(self, server_client_two_frame_buf):
        """Client pauses because buffer is full, empties buffer and attempt to resume, but
        finds that simulation has already ended and raises EOF"""
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        client.get_imdframe()
        client.get_imdframe()
        # client has free frame. should send resume
        server.expect_packet(IMDHeaderType.IMD_RESUME)
        # simulation is over. client should raise EOF
        server.disconnect()
        with pytest.raises(EOFError):
            client.get_imdframe()

    def test_pause_resume_no_disconnect(self, server_client_two_frame_buf):
        """Client pauses because buffer is full, empties buffer and attempt to resume, but
        finds that simulation has already ended (but has not yet disconnected) and raises EOF
        """
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        client.get_imdframe()
        client.get_imdframe()
        # client has free frame. should send resume
        server.expect_packet(IMDHeaderType.IMD_RESUME)
        # simulation is over. client should raise EOF
        with pytest.raises(EOFError):
            client.get_imdframe()
        # server should receive disconnect from client (though it doesn't have to do anything)
        server.expect_packet(IMDHeaderType.IMD_DISCONNECT)

    @pytest.mark.parametrize("cont", [True, False])
    def test_continue_after_disconnect(self, server_client, cont):
        server, client = server_client(continue_after_disconnect=cont)
        server.expect_packet(
            IMDHeaderType.IMD_WAIT, expected_length=(int)(not cont)
        )

    @pytest.mark.parametrize("read_error", [TimeoutError, ConnectionError])
    def test_await_IMD_handshake_error_on_read_buf_failure(
        self, server_client, monkeypatch, read_error
    ):
        _, client = server_client()

        def _raise_read_error(sock, buf):
            raise read_error()

        monkeypatch.setattr(
            sys.modules[client.__class__.__module__],
            "read_into_buf",
            _raise_read_error,
        )

        with pytest.raises(
            ConnectionError, match="No handshake packet received"
        ) as exc_info:
            client._await_IMD_handshake()

        assert isinstance(exc_info.value.__cause__, read_error)

    def test_timeout_warning_low_value(self, server_client, caplog):
        """Test that warning is issued for timeout values <= 1 second"""
        with caplog.at_level(logging.WARNING):
            server, client = server_client(timeout=1)

        # Check that warning was logged
        assert any(
            "timeout value of 1 second(s) is very low" in record.message
            for record in caplog.records
        )

    @pytest.mark.parametrize("timeout_val", [2, 10])
    def test_timeout_within_limit(self, server_client, universe, timeout_val):
        """Test that timeout does not trigger when server responds within timeout period"""
        server, client = server_client(timeout=timeout_val)

        # Sleep for less than timeout before sending frames
        time.sleep(timeout_val - 1)
        server.send_frame(0)

        # Should successfully receive frame without timeout
        imdf = client.get_imdframe()
        assert_allclose(universe.trajectory[0].positions, imdf.positions)

    @pytest.mark.parametrize("timeout_val", [2, 10])
    def test_timeout_when_exceeded(self, server_client, timeout_val):
        """Test that timeout triggers EOFError when server doesn't respond within timeout period"""
        server, client = server_client(timeout=timeout_val)

        # Sleep for longer than timeout without sending any frames
        time.sleep(timeout_val + 1)

        # Client should timeout and raise EOFError when trying to get first frame
        with pytest.raises(EOFError) as exc_info:
            client.get_imdframe()

        # Verify TimeoutError is somewhere in the exception chain
        exception_chain = []
        current = exc_info.value
        while current is not None:
            exception_chain.append(type(current))
            current = current.__cause__

        assert TimeoutError in exception_chain

    def test_single_threaded_client_reads_frame_and_eof(
        self, server_client, universe
    ):
        server, client = server_client(multithreaded=False)

        server.send_frame(0)

        # Check one frame data by comparing positions
        imdf = client.get_imdframe()
        assert_allclose(universe.trajectory[0].positions, imdf.positions)

        # diconnect to check EOF handling in singlethreaded code
        server.disconnect()

        with pytest.raises(EOFError):
            client.get_imdframe()

    def test_single_threaded_get_imdframe_reraises_eoferror(
        self, server_client, monkeypatch
    ):
        _server, client = server_client(multithreaded=False)

        def _raise_eoferror():
            raise EOFError("test EOF")

        monkeypatch.setattr(
            client._producer, "_parse_imdframe", _raise_eoferror
        )

        with pytest.raises(EOFError):
            client._producer._get_imdframe()

    def test_single_threaded_get_imdframe_wraps_unexpected_errors(
        self, server_client, monkeypatch
    ):
        _server, client = server_client(multithreaded=False)

        def _raise_valueerror():
            raise ValueError("test ValueError")

        monkeypatch.setattr(
            client._producer,
            "_parse_imdframe",
            _raise_valueerror,
        )

        with pytest.raises(RuntimeError, match="An unexpected error occurred"):
            client._producer._get_imdframe()

    def test_trate_not_sent_for_v3(self, universe, imdsinfo, caplog):
        server = InThreadIMDServer(universe.trajectory)
        server.set_imdsessioninfo(imdsinfo)
        server.handshake_sequence("localhost", first_frame=False)
        with caplog.at_level(logging.WARNING):
            client = IMDClient(
                "localhost",
                server.port,
                universe.atoms.n_atoms,
                transmission_rate=8,
            )
        server.join_accept_thread()
        server.expect_no_packet()
        assert any(
            "transmission_rate=8 was provided but is ignored for IMDv3"
            in record.message
            for record in caplog.records
        )
        client.stop()
        server.cleanup()


class TestIMDClientV2(IMDClientTest):
    @pytest.mark.parametrize("cont", [True, False])
    def test_continue_after_disconnect_not_supported_for_v2(
        self, universe, imdsinfo, cont
    ):
        server = InThreadIMDServer(universe.trajectory)
        server.set_imdsessioninfo(imdsinfo)
        server.handshake_sequence("localhost", first_frame=False)
        with pytest.raises(
            ValueError,
            match="continue_after_disconnect is only supported for IMDv3",
        ):
            IMDClient(
                "localhost",
                server.port,
                universe.atoms.n_atoms,
                continue_after_disconnect=cont,
            )
        server.cleanup()

    @pytest.mark.parametrize("rate", [1, 8])
    def test_trate_sent_after_go_for_v2(self, universe, imdsinfo, rate):
        server = InThreadIMDServer(universe.trajectory)
        server.set_imdsessioninfo(imdsinfo)
        server.handshake_sequence("localhost", first_frame=False)
        client = IMDClient(
            "localhost",
            server.port,
            universe.atoms.n_atoms,
            transmission_rate=rate,
        )
        server.join_accept_thread()
        server.expect_packet(IMDHeaderType.IMD_TRATE, expected_length=rate)
        client.stop()
        server.cleanup()

    def test_pause_pause_continue(self, server_client_two_frame_buf):
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        # Client's buffer is filled; client should send pause.
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        # Empty buffer.
        client.get_imdframe()
        # Only the second call actually frees buffer memory.
        client.get_imdframe()
        # IMDv2 uses IMD_PAUSE for both pause and unpause.
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        server.send_frame(1)
        client.get_imdframe()

    def test_pause_pause_disconnect(self, server_client_two_frame_buf):
        """Client pauses because buffer is full, empties buffer and attempts to
        unpause with a second IMD_PAUSE, but simulation has already ended and
        raises EOF."""
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        client.get_imdframe()
        client.get_imdframe()
        # IMDv2 uses IMD_PAUSE for both pause and unpause.
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        # Simulation is over; client should raise EOF.
        server.disconnect()
        with pytest.raises(EOFError):
            client.get_imdframe()

    def test_pause_pause_no_disconnect(self, server_client_two_frame_buf):
        """Client pauses because buffer is full, empties buffer and attempts to
        unpause with a second IMD_PAUSE, but simulation has already ended (without
        disconnecting) and raises EOF."""
        server, client = server_client_two_frame_buf
        server.send_frames(0, 2)
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        client.get_imdframe()
        client.get_imdframe()
        # IMDv2 uses IMD_PAUSE for both pause and unpause.
        server.expect_packet(IMDHeaderType.IMD_PAUSE)
        # Simulation is over; client should raise EOF.
        with pytest.raises(EOFError):
            client.get_imdframe()
        # Server should receive disconnect from client (though it doesn't have to do anything).
        server.expect_packet(IMDHeaderType.IMD_DISCONNECT)

    def test_reads_multiple_leading_energies_before_coords(
        self, server_client, caplog
    ):
        server, client = server_client()

        with caplog.at_level(logging.WARNING, logger="imdclient.IMDClient"):
            endianness = client.get_imdsessioninfo().endianness
            # Send >3 leading energy packets before coordinates.
            for i in range(4):
                energy_header = create_header_bytes(
                    IMDHeaderType.IMD_ENERGIES, 1
                )
                energies = create_energy_bytes(
                    i,
                    i + 1,
                    i + 2,
                    i + 3,
                    i + 4,
                    i + 5,
                    i + 6,
                    i + 7,
                    i + 8,
                    i + 9,
                    endianness,
                )
                server.conn.sendall(energy_header + energies)

            pos_header = create_header_bytes(
                IMDHeaderType.IMD_FCOORDS, server.traj.n_atoms
            )
            pos = universe_frame0 = server.traj[0].positions
            pos_bytes = pos.astype(f"{endianness}f", copy=False).tobytes()
            server.conn.sendall(pos_header + pos_bytes)

            imdf = client.get_imdframe()

        assert imdf.energies is not None
        assert imdf.energies["step"] == 3
        assert_allclose(universe_frame0, imdf.positions)
        assert any(
            "Received 4 leading IMDv2 energy packets" in rec.message
            for rec in caplog.records
        )

    def test_reads_no_leading_energy_packets(self, server_client, caplog):
        server, client = server_client()

        with caplog.at_level(logging.WARNING, logger="imdclient.IMDClient"):
            endianness = client.get_imdsessioninfo().endianness
            # Send coords only, no leading energy packet.
            pos_header = create_header_bytes(
                IMDHeaderType.IMD_FCOORDS, server.traj.n_atoms
            )
            pos = server.traj[0].positions
            pos_bytes = pos.astype(f"{endianness}f", copy=False).tobytes()
            server.conn.sendall(pos_header + pos_bytes)

            imdf = client.get_imdframe()

        assert imdf.energies is None
        assert_allclose(pos, imdf.positions)
        assert any(
            "Received 0 leading IMDv2 energy packets" in rec.message
            for rec in caplog.records
        )

    def test_uses_previous_energies_when_frame_has_coords_only(
        self, server_client
    ):
        server, client = server_client()

        # First frame with energies sets the cache.
        server.send_frame(0)
        first = client.get_imdframe()
        assert first.energies is not None
        prev_step = first.energies["step"]

        # Second frame: send only coords; should reuse previous energies.
        endianness = client.get_imdsessioninfo().endianness
        pos_header = create_header_bytes(
            IMDHeaderType.IMD_FCOORDS, server.traj.n_atoms
        )
        pos = server.traj[1].positions
        pos_bytes = pos.astype(f"{endianness}f", copy=False).tobytes()
        server.conn.sendall(pos_header + pos_bytes)

        second = client.get_imdframe()
        assert second.energies is not None
        assert second.energies["step"] == prev_step
        assert_allclose(pos, second.positions)

    @pytest.mark.parametrize("multithreaded", [False, True])
    def test_reads_energies_after_coordinate_only_frames(
        self, server_client, universe, imdsinfo, multithreaded
    ):
        frame_size = imdframe_memsize(universe.trajectory.n_atoms, imdsinfo)
        server, client = server_client(
            multithreaded=multithreaded, buffer_size=2 * frame_size, timeout=2
        )

        # The first packet arrives after both initial buffer slots were used.
        # An intervening coordinate-only frame should keep the previous values.
        energy_steps = [None, None, 2, 2, 4]
        energy_packets = [False, False, True, False, True]
        first_energies = None
        for index, (send_energy, expected_step) in enumerate(
            zip(energy_packets, energy_steps)
        ):
            imdsinfo.energies = send_energy
            server.send_frame(index)
            frame = client.get_imdframe()
            assert_allclose(frame.positions, server.traj[index].positions)
            if expected_step is None:
                assert frame.energies is None
            else:
                assert frame.energies["step"] == expected_step
                assert frame.energies["potential_energy"] == expected_step + 3
            if index == 2:
                first_energies = frame.energies

        # A new energy packet must not rewrite the previous cached block.
        assert first_energies["step"] == 2

    @pytest.mark.parametrize(
        "packet_type",
        [
            IMDHeaderType.IMD_TIME,
            IMDHeaderType.IMD_BOX,
            IMDHeaderType.IMD_VELOCITIES,
            IMDHeaderType.IMD_FORCES,
        ],
    )
    def test_unexpected_packet_type_in_v2(self, server_client, packet_type):
        """IMDv2 rejects v3-only packet types received before coordinates."""
        server, client = server_client()

        server.conn.sendall(create_header_bytes(packet_type, 1))

        with pytest.raises(EOFError) as exc_info:
            client.get_imdframe()

        assert f"Unexpected packet type {packet_type.name}" in str(
            exc_info.value
        )


class TestIMDClientV3ContextManager(IMDClientTest):
    @pytest.fixture
    def imdsinfo(self):
        return create_default_imdsinfo_v3()

    @pytest.fixture
    def server(self, universe, imdsinfo):
        server = InThreadIMDServer(universe.trajectory)
        server.set_imdsessioninfo(imdsinfo)
        yield server
        server.cleanup()

    def test_context_manager_traj_unchanged(self, server, universe):
        server.handshake_sequence("localhost", first_frame=False)

        i = 0
        with IMDClient(
            "localhost", server.port, universe.trajectory.n_atoms
        ) as client:
            server.send_frames(0, 5)
            while i < 5:
                imdf = client.get_imdframe()
                assert_allclose(universe.trajectory[i].time, imdf.time)
                assert_allclose(universe.trajectory[i].dt, imdf.dt)
                assert_allclose(universe.trajectory[i].data["step"], imdf.step)
                assert_allclose(
                    universe.trajectory[i].positions, imdf.positions
                )
                assert_allclose(
                    universe.trajectory[i].velocities, imdf.velocities
                )
                assert_allclose(universe.trajectory[i].forces, imdf.forces)
                assert_allclose(
                    universe.trajectory[i].triclinic_dimensions, imdf.box
                )
                i += 1
        server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
        assert i == 5


class TestIMDFrameBuffer:
    @pytest.fixture
    def imdsinfo(self):
        return create_default_imdsinfo_v3()

    def test_pop_empty_imdframe_raises_when_consumer_finished(self, imdsinfo):
        buffer_size = imdframe_memsize(1, imdsinfo)
        buffer = IMDFrameBuffer(imdsinfo, n_atoms=1, buffer_size=buffer_size)

        buffer.pop_empty_imdframe()
        buffer.notify_consumer_finished()

        with pytest.raises(EOFError, match="Consumer has finished"):
            buffer.pop_empty_imdframe()

    def test_pop_full_imdframe_raises_when_producer_finished(self, imdsinfo):
        buffer_size = imdframe_memsize(1, imdsinfo)
        buffer = IMDFrameBuffer(imdsinfo, n_atoms=1, buffer_size=buffer_size)

        buffer.notify_producer_finished()

        with pytest.raises(EOFError, match="Producer has finished"):
            buffer.pop_full_imdframe()

    # simple test below to cover Error raising but doesn't test if the Error is raised
    # when consumer finishes while the `wait_for_space()` is running
    # TODO: add threaded test to properly test this scenario
    def test_wait_for_space_raises_when_consumer_finished(self, imdsinfo):
        buffer_size = imdframe_memsize(1, imdsinfo) * 2
        buffer = IMDFrameBuffer(imdsinfo, n_atoms=1, buffer_size=buffer_size)

        # Drain empty slots so buffer is below unpause threshold
        buffer.pop_empty_imdframe()
        buffer.pop_empty_imdframe()
        buffer.notify_consumer_finished()

        with pytest.raises(
            RuntimeError, match="Error waiting for space in buffer"
        ) as exc_info:
            buffer.wait_for_space()

        assert isinstance(exc_info.value.__cause__, EOFError)
        assert "Consumer has finished" in str(exc_info.value.__cause__)


@pytest.mark.parametrize("shell_kind", ["plain", "terminal", "kernel"])
def test_cleanup_hooks_only_require_a_kernel_in_jupyter(monkeypatch, shell_kind):
    module = importlib.import_module("imdclient.IMDClient")
    kernel = SimpleNamespace()
    shell = {
        "plain": None,
        "terminal": SimpleNamespace(),
        "kernel": SimpleNamespace(kernel=kernel),
    }[shell_kind]
    monkeypatch.setitem(
        sys.modules, "IPython", SimpleNamespace(get_ipython=lambda: shell)
    )
    monkeypatch.setattr(module.IMDClient, "_connect_to_server", Mock())
    monkeypatch.setattr(
        module.IMDClient,
        "_await_IMD_handshake",
        Mock(return_value=SimpleNamespace(version=2)),
    )
    monkeypatch.setattr(module.IMDClient, "_go", Mock())
    monkeypatch.setattr(module, "IMDFrameBuffer", Mock())
    producer = Mock()
    monkeypatch.setattr(module, "IMDProducerV2", Mock(return_value=producer))
    monkeypatch.setattr(module.signal, "signal", Mock())
    register = Mock()
    monkeypatch.setattr(module.atexit, "register", register)

    client = module.IMDClient("localhost", 0, n_atoms=1)

    producer.start.assert_called_once_with()
    register.assert_called_once_with(client.stop)
    if shell_kind == "kernel":
        assert kernel.pre_handler_hook() is None
        assert kernel.post_handler_hook() is None
    else:
        assert not hasattr(kernel, "pre_handler_hook")
        assert not hasattr(kernel, "post_handler_hook")


class TestIMDClientInterrupts:
    @pytest.fixture
    def universe(self):
        return mda.Universe(COORDINATES_TOPOLOGY, COORDINATES_H5MD)

    @pytest.fixture
    def imdsinfo(self):
        return create_default_imdsinfo_v3()

    @pytest.fixture
    def make_server(self, universe, imdsinfo):
        servers = []

        def _make_server():
            server = InThreadIMDServer(universe.trajectory)
            server.set_imdsessioninfo(imdsinfo)
            server.handshake_sequence("localhost", first_frame=False)
            servers.append(server)
            return server

        yield _make_server

        for server in servers:
            server.cleanup()

    def test_sigint_interrupts_blocked_stream_and_restores_handlers(
        self, make_server, universe
    ):
        orig_sigint = signal.getsignal(signal.SIGINT)
        orig_sigterm = signal.getsignal(signal.SIGTERM)
        server = make_server()
        client = IMDClient(
            "localhost", server.port, universe.atoms.n_atoms, timeout=30
        )
        server.join_accept_thread()
        timer = threading.Timer(
            0.2, lambda: os.kill(os.getpid(), signal.SIGINT)
        )
        t0 = time.monotonic()
        timer.start()
        try:
            with pytest.raises(KeyboardInterrupt):
                client.get_imdframe()
            elapsed = time.monotonic() - t0
            assert elapsed < 2.0
            server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
            client._producer.join(timeout=2.0)
            assert not client._producer.is_alive()
            assert signal.getsignal(signal.SIGINT) == orig_sigint
            assert signal.getsignal(signal.SIGTERM) == orig_sigterm
        finally:
            timer.cancel()
            client.stop()
            signal.signal(signal.SIGINT, orig_sigint)
            signal.signal(signal.SIGTERM, orig_sigterm)

    def test_sigint_interrupts_mdanalysis_streaming_loop(
        self, make_server, universe
    ):
        orig_sigint = signal.getsignal(signal.SIGINT)
        server = make_server()
        disconnect_seen = threading.Event()

        def _feed_and_interrupt():
            server.join_accept_thread()
            server.send_frames(0, 2)
            time.sleep(0.2)
            os.kill(os.getpid(), signal.SIGINT)
            try:
                server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
                disconnect_seen.set()
            except Exception:
                pass

        feeder = threading.Thread(target=_feed_and_interrupt, daemon=True)
        feeder.start()
        finally_ran = False
        t0 = time.monotonic()
        try:
            with pytest.raises(KeyboardInterrupt):
                u = mda.Universe(
                    COORDINATES_TOPOLOGY,
                    f"imd://localhost:{server.port}",
                    timeout=30,
                )
                try:
                    for _ts in u.trajectory:
                        pass
                finally:
                    finally_ran = True
                    u.trajectory.close()
            assert finally_ran
            assert time.monotonic() - t0 < 2.0
            feeder.join(timeout=2.0)
            assert disconnect_seen.is_set()
            assert signal.getsignal(signal.SIGINT) == orig_sigint
        finally:
            signal.signal(signal.SIGINT, orig_sigint)

    def test_sigint_interrupts_with_queued_frames(self, make_server, universe):
        orig_sigint = signal.getsignal(signal.SIGINT)
        server = make_server()
        client = IMDClient(
            "localhost", server.port, universe.atoms.n_atoms, timeout=30
        )
        server.join_accept_thread()
        try:
            server.send_frames(0, 3)
            deadline = time.monotonic() + 2.0
            while (
                client._buf._full_q.qsize() < 3 and time.monotonic() < deadline
            ):
                time.sleep(0.01)
            assert client._buf._full_q.qsize() == 3

            with pytest.raises(KeyboardInterrupt):
                os.kill(os.getpid(), signal.SIGINT)

            assert client._buf._consumer_finished
            with pytest.raises(EOFError):
                client.get_imdframe()
            assert client._buf._full_q.qsize() == 3
            server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
            client._producer.join(timeout=2.0)
            assert not client._producer.is_alive()
            assert signal.getsignal(signal.SIGINT) == orig_sigint
        finally:
            client.stop()
            signal.signal(signal.SIGINT, orig_sigint)

    @pytest.mark.parametrize(
        "lock_attr", ["_empty_imdf_avail", "_full_imdf_avail"]
    )
    def test_signal_handler_does_not_deadlock_when_buffer_lock_held(
        self, make_server, universe, lock_attr
    ):
        orig_sigint = signal.getsignal(signal.SIGINT)
        server = make_server()
        client = IMDClient(
            "localhost", server.port, universe.atoms.n_atoms, timeout=30
        )
        server.join_accept_thread()
        try:
            cond = getattr(client._buf, lock_attr)
            with cond:
                with pytest.raises(KeyboardInterrupt):
                    client.signal_handler(signal.SIGINT, None)
            server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
            client._producer.join(timeout=2.0)
            assert not client._producer.is_alive()
            assert signal.getsignal(signal.SIGINT) == orig_sigint
        finally:
            client.stop()
            signal.signal(signal.SIGINT, orig_sigint)

    def test_sigint_unblocks_paused_producer_in_wait_for_space(
        self, make_server, universe, imdsinfo
    ):
        orig_sigint = signal.getsignal(signal.SIGINT)
        buffer_size = imdframe_memsize(universe.atoms.n_atoms, imdsinfo) * 2
        server = make_server()
        client = IMDClient(
            "localhost",
            server.port,
            universe.atoms.n_atoms,
            buffer_size=buffer_size,
            timeout=30,
        )
        server.join_accept_thread()
        try:
            server.send_frames(0, 2)
            server.expect_packet(IMDHeaderType.IMD_PAUSE)
            with pytest.raises(KeyboardInterrupt):
                os.kill(os.getpid(), signal.SIGINT)
            server.expect_packet(IMDHeaderType.IMD_DISCONNECT)
            client._producer.join(timeout=2.0)
            assert not client._producer.is_alive()
        finally:
            client.stop()
            signal.signal(signal.SIGINT, orig_sigint)

    @pytest.mark.parametrize("shutdown_mode", ["stop", "sigint", "eof"])
    def test_jupyter_hooks_preserved_across_cells_and_restored(
        self, monkeypatch, make_server, universe, shutdown_mode
    ):
        orig_sigint = signal.getsignal(signal.SIGINT)
        orig_sigterm = signal.getsignal(signal.SIGTERM)
        saved = {}

        def orig_pre():
            saved["handler"] = signal.signal(
                signal.SIGINT, signal.default_int_handler
            )

        def orig_post():
            signal.signal(signal.SIGINT, saved["handler"])

        kernel = SimpleNamespace(
            pre_handler_hook=orig_pre,
            post_handler_hook=orig_post,
        )
        monkeypatch.setitem(
            sys.modules,
            "IPython",
            SimpleNamespace(get_ipython=lambda: SimpleNamespace(kernel=kernel)),
        )
        server = make_server()
        try:
            # Cell 1 creates client
            kernel.pre_handler_hook()
            client = IMDClient(
                "localhost", server.port, universe.atoms.n_atoms, timeout=30
            )
            server.join_accept_thread()
            kernel.post_handler_hook()

            # Cell 2 runs pre_handler_hook: client handler remains active
            kernel.pre_handler_hook()
            assert signal.getsignal(signal.SIGINT) == client.signal_handler
            kernel.post_handler_hook()

            if shutdown_mode == "stop":
                client.stop()
            elif shutdown_mode == "sigint":
                kernel.pre_handler_hook()
                with pytest.raises(KeyboardInterrupt):
                    os.kill(os.getpid(), signal.SIGINT)
                kernel.post_handler_hook()
            else:
                server.disconnect()
                with pytest.raises(EOFError):
                    client.get_imdframe()

            assert kernel.pre_handler_hook is orig_pre
            assert kernel.post_handler_hook is orig_post
            assert signal.getsignal(signal.SIGINT) == orig_sigint
            assert signal.getsignal(signal.SIGTERM) == orig_sigterm
        finally:
            signal.signal(signal.SIGINT, orig_sigint)
            signal.signal(signal.SIGTERM, orig_sigterm)

    def test_multithreaded_client_in_worker_thread(self, make_server, universe):
        server = make_server()
        errors = []

        def _worker():
            try:
                client = IMDClient(
                    "localhost",
                    server.port,
                    universe.atoms.n_atoms,
                    timeout=10,
                )
                server.join_accept_thread()
                server.send_frame(0)
                client.get_imdframe()
                client.stop()
            except Exception as exc:
                errors.append(exc)

        thread = threading.Thread(target=_worker)
        thread.start()
        thread.join(timeout=5.0)
        assert not thread.is_alive()
        assert errors == []
