"""IMDClient module
================

The :mod:`IMDClient` module contains the classes for managing IMD
connections. A user should only need :class:`IMDClient` and understand the data
format of :class:`IMDFrame`. The producer and buffer classes read the socket;
typical use does not construct them directly.

.. autoclass:: IMDClient
   :members:

.. autoclass:: IMDFrame
   :members:

.. autoclass:: BaseIMDProducer
   :members:
   :inherited-members:

.. autoclass:: IMDProducerV2
   :members:
   :inherited-members:

.. autoclass:: IMDProducerV3
   :members:
   :inherited-members:

.. autoclass:: IMDFrameBuffer
   :members:

"""

import socket
import threading
from .IMDProtocol import *
from .utils import read_into_buf, sock_contains_data, timeit
import logging
import queue
import time
import numpy as np
from typing import Union, Dict
import os
import signal
import atexit

logger = logging.getLogger(__name__)


class IMDClient:
    """
    Class to manage an IMDv3 or IMDv2 connection.

    When the class is instantiated, a connection to the MD engine at the given
    `host` and `port` is established, the handshake is exchanged, and the go
    command is issued to the MD engine. The format of the stream (v2 or v3) is
    detected from the handshake. Other parameters can be used to configure how
    interruptions to the connection are handled.

    Repeated calls to :meth:`get_imdframe` read the trajectory data from the
    stream, frame by frame at intervals configured by the transmission rate.
    

    Parameters
    ----------
    host : str
        Hostname of the server
    port : int
        Port number of the server
    n_atoms : int
        Number of atoms in the simulation
    socket_bufsize : int, (optional)
        Size of the socket buffer in bytes. Default is to use the system
        default.
    multithreaded : bool, optional [``True``]
        When ``True``, two threads are used. The calling thread and an
        additional background thread share an :class:`IMDFrameBuffer`. The
        background thread reads the socket and stores frames in that buffer
        for later use, and can pause or resume the simulation. When
        ``False``, only the calling thread is used and no buffer is created.
        :meth:`get_imdframe` reads each frame directly from the socket, and
        no pause or resume packet is sent.
    buffer_size : int, optional
        :class:`IMDFrameBuffer` will be filled with as many
        :class:`IMDFrame` objects as fit in `buffer_size` bytes [``10MB``]
    timeout : int, optional
        Timeout for the socket in seconds [``600``]
    continue_after_disconnect : bool, optional [``None``]
        If True, the client will attempt to change the simulation engine's
        waiting behavior to non-blocking after the client disconnects. If
        False, the client will attempt to change it to blocking. If None, the
        client will not attempt to change the simulation engine's behavior.
        Only supported for IMDv3; must be ``None`` for IMDv2 connections.
    transmission_rate : int, optional [``None``]
        IMD :ref:`transmission rate <transmission-rate>` to send after the go
        packet (for IMDv2 only). The transmission rate is the number of
        integration steps between each IMD frame; see :doc:`protocol_v3` for
        more details.

        If ``None``, no ``IMD_TRATE`` packet is sent. IMDv2 in LAMMPS and NAMD
        allow setting the rate in the simulation input file instead.
        GROMACS IMDv2 ignores ``IMD-nst`` in the ``*.mdp`` file; the engine
        starts with a default rate of 1 until the client sends ``IMD_TRATE``.

        .. versionadded:: 0.3.0
    **kwargs : dict (optional)
        Additional keyword arguments to pass to the :class:`BaseIMDProducer`
        and :class:`IMDFrameBuffer`


 
    .. warning::

       When using GROMACS with IMDv2, users should set `transmission_rate`
       explicitly.  Otherwise the GROMACS default of 1 will be chosen. This
       default setting will send every integrator time step and may impact
       performance substantially.    

    .. versionadded:: 0.3.0
       Added ``transmission_rate`` parameter to set the IMDv2 transmission
       rate from the client (via an ``IMD_TRATE`` packet) after the go packet
       is sent.

    """

    def __init__(
        self,
        host,
        port,
        n_atoms,
        socket_bufsize=None,
        multithreaded=True,
        continue_after_disconnect=None,
        transmission_rate=None,
        **kwargs,
    ):

        # Warn if timeout is overly optimistic
        if "timeout" in kwargs and kwargs["timeout"] <= 1:
            logger.warning(
                f"IMDClient: timeout value of {kwargs['timeout']} second(s) is very low and may lead to "
                "premature disconnection by the client. Consider using a higher value (default is 600 seconds)."
            )

        self._stopped = False
        self._disconnected = False
        self._signals_installed = False
        self._prev_sigint_handler = None
        self._prev_sigterm_handler = None
        self._jupyter_kernel = None
        self._has_orig_pre_handler_hook = False
        self._has_orig_post_handler_hook = False
        self._orig_pre_handler_hook = None
        self._orig_post_handler_hook = None
        self._pre_handler_hook = None
        self._post_handler_hook = None
        self._atexit_registered = False
        self._conn = self._connect_to_server(host, port, socket_bufsize)
        self._imdsinfo = self._await_IMD_handshake()
        self._multithreaded = multithreaded
        self._continue_after_disconnect = continue_after_disconnect

        if (
            self._imdsinfo.version == 2
            and self._continue_after_disconnect is not None
        ):
            self._conn.close()
            raise ValueError(
                "IMDClient: continue_after_disconnect is only supported for IMDv3"
            )

        if self._multithreaded:
            self._buf = IMDFrameBuffer(
                self._imdsinfo,
                n_atoms,
                **kwargs,
            )
            self._error_queue = queue.Queue()
        else:
            self._buf = None
            self._error_queue = None
        if self._imdsinfo.version == 2:
            self._producer = IMDProducerV2(
                self._conn,
                self._buf,
                self._imdsinfo,
                n_atoms,
                multithreaded,
                self._error_queue,
                **kwargs,
            )
        elif self._imdsinfo.version == 3:
            self._producer = IMDProducerV3(
                self._conn,
                self._buf,
                self._imdsinfo,
                n_atoms,
                multithreaded,
                self._error_queue,
                **kwargs,
            )

        self._go()

        if transmission_rate is not None:
            if self._imdsinfo.version == 2:
                self._trate(transmission_rate)
            elif self._imdsinfo.version == 3:
                logger.warning(
                    "IMDClient: transmission_rate=%s was provided but is ignored for "
                    "IMDv3 and not automatically sent/set on the server.",
                    transmission_rate,
                )

        if self._multithreaded:
            self._install_cleanup_hooks()
            self._producer.start()

    def _install_cleanup_hooks(self):
        # Disconnect MUST occur. This covers typical cases (Python, IPython)
        # when constructed on the main thread.
        if threading.current_thread() is threading.main_thread():
            self._prev_sigint_handler = signal.getsignal(signal.SIGINT)
            self._prev_sigterm_handler = signal.getsignal(signal.SIGTERM)
            signal.signal(signal.SIGINT, self.signal_handler)
            signal.signal(signal.SIGTERM, self.signal_handler)
            self._signals_installed = True

        # Disconnect and socket shutdown MUST occur. This covers Jupyter use
        # since in jupyter, the signal handler is reset to the default
        # by pre- and post- hooks
        # https://stackoverflow.com/questions/70841648/jupyter-reverts-signal-handler-to-default-when-running-next-cell
        try:
            from IPython import get_ipython
        except ImportError:
            pass
        else:
            kernel = getattr(get_ipython(), "kernel", None)
            if kernel is not None:
                self._jupyter_kernel = kernel
                self._has_orig_pre_handler_hook = hasattr(
                    kernel, "pre_handler_hook"
                )
                self._orig_pre_handler_hook = getattr(
                    kernel, "pre_handler_hook", None
                )
                self._has_orig_post_handler_hook = hasattr(
                    kernel, "post_handler_hook"
                )
                self._orig_post_handler_hook = getattr(
                    kernel, "post_handler_hook", None
                )

                def _pre_handler_hook():
                    if callable(self._orig_pre_handler_hook):
                        self._orig_pre_handler_hook()
                    if (
                        not self._stopped
                        and threading.current_thread()
                        is threading.main_thread()
                    ):
                        curr = signal.getsignal(signal.SIGINT)
                        if curr != self.signal_handler:
                            self._prev_sigint_handler = curr
                        signal.signal(signal.SIGINT, self.signal_handler)
                        self._signals_installed = True
                    return None

                def _post_handler_hook():
                    if callable(self._orig_post_handler_hook):
                        self._orig_post_handler_hook()
                    return None

                self._pre_handler_hook = _pre_handler_hook
                self._post_handler_hook = _post_handler_hook
                kernel.pre_handler_hook = _pre_handler_hook
                kernel.post_handler_hook = _post_handler_hook
                logger.debug("Running in Jupyter")

        # Final case: error is raised outside of IMDClient code
        logger.debug("Registering atexit")
        atexit.register(self.stop)
        self._atexit_registered = True

    def _restore_cleanup_hooks(self):
        if self._jupyter_kernel is not None:
            kernel = self._jupyter_kernel
            if getattr(kernel, "pre_handler_hook", None) is (
                self._pre_handler_hook
            ):
                if self._has_orig_pre_handler_hook:
                    kernel.pre_handler_hook = self._orig_pre_handler_hook
                else:
                    delattr(kernel, "pre_handler_hook")
            if getattr(kernel, "post_handler_hook", None) is (
                self._post_handler_hook
            ):
                if self._has_orig_post_handler_hook:
                    kernel.post_handler_hook = self._orig_post_handler_hook
                else:
                    delattr(kernel, "post_handler_hook")
            self._jupyter_kernel = None

        if (
            self._signals_installed
            and threading.current_thread() is threading.main_thread()
        ):
            if (
                self._prev_sigint_handler is not None
                and signal.getsignal(signal.SIGINT) == self.signal_handler
            ):
                signal.signal(signal.SIGINT, self._prev_sigint_handler)
            if (
                self._prev_sigterm_handler is not None
                and signal.getsignal(signal.SIGTERM) == self.signal_handler
            ):
                signal.signal(signal.SIGTERM, self._prev_sigterm_handler)
            self._signals_installed = False

        if self._atexit_registered:
            atexit.unregister(self.stop)
            self._atexit_registered = False

    def signal_handler(self, *args, **kwargs):
        """
        Catch SIGINT/SIGTERM to allow clean shutdown before propagating.

        This also ensures that main thread execution doesn't get stuck
        waiting in ``buf.pop_full_imdframe()``"""
        signum = args[0] if len(args) >= 1 else kwargs.get("signum")
        frame = args[1] if len(args) >= 2 else kwargs.get("frame")
        prev_sigint = self._prev_sigint_handler
        prev_sigterm = self._prev_sigterm_handler

        # Avoid acquiring logging locks inside a signal handler.
        self._stop(from_signal=True)

        if signum == signal.SIGINT:
            if callable(prev_sigint) and prev_sigint != self.signal_handler:
                prev_sigint(signum, frame)
            elif prev_sigint != signal.SIG_IGN:
                raise KeyboardInterrupt
        elif signum == signal.SIGTERM:
            if callable(prev_sigterm) and prev_sigterm != self.signal_handler:
                prev_sigterm(signum, frame)
            elif prev_sigterm != signal.SIG_IGN:
                if (
                    threading.current_thread() is threading.main_thread()
                    and signal.getsignal(signal.SIGTERM) == self.signal_handler
                ):
                    signal.signal(signal.SIGTERM, signal.SIG_DFL)
                os.kill(os.getpid(), signal.SIGTERM)

    def get_imdframe(self):
        """Method to read the next trajectory frame from the stream.
        
        Returns
        -------
        IMDFrame
            The next frame from the IMD server; see :class:`IMDFrame` for
            details of the data structure and how to use it.
        
        Raises
        ------
        EOFError
            If there are no more frames to read from the stream, or if the
            producer thread stopped due to an error.

            For API stability, errors raised in the producer thread (including
            :class:`RuntimeError` for mismatches such as incorrect
            atom counts) are raised eventually as :exc:`EOFError`. The original
            exception message in the case for a multithreaded client is available
            in the error queue.

        """
        if self._multithreaded:
            try:
                return self._buf.pop_full_imdframe()
            except EOFError as e:
                # in this case, consumer is already finished
                # and doesn't need to be notified
                logger.debug(f"IMDClient: Multithreaded connection ended")
                self.stop()

                try:
                    error = self._error_queue.get_nowait()
                except queue.Empty:
                    raise EOFError from e
                else:
                    raise EOFError(str(error)) from error
        else:
            try:
                return self._producer._get_imdframe()
            except EOFError as e:
                logger.debug(f"IMDClient: Single-threaded connection ended")
                self.stop()
                raise EOFError from e

    def get_imdsessioninfo(self):
        """
        Get the session info data structure.
        
        Returns
        -------
        IMDSessionInfo
            Information about the IMD session
        """
        return self._imdsinfo

    def stop(self):
        """
        Stop the client and close the connection
        """
        self._stop(from_signal=False)

    def _stop(self, *, from_signal=False):
        if self._stopped:
            return
        self._stopped = True
        if self._multithreaded and self._buf is not None:
            self._buf.notify_consumer_finished(from_signal=from_signal)
        self._disconnect(from_signal=from_signal)
        self._restore_cleanup_hooks()

    def _connect_to_server(self, host, port, socket_bufsize):
        """
        Establish connection with the server, failing out instantly if server is not running
        """
        conn = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        if socket_bufsize is not None:
            # Default (linux):
            # /proc/sys/net/core/rmem_default
            # Max (linux):
            # /proc/sys/net/core/rmem_max
            conn.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, socket_bufsize)
        try:
            logger.debug(f"IMDClient: Connecting to {host}:{port}")
            conn.connect((host, port))
        except ConnectionRefusedError:
            raise ConnectionRefusedError(
                f"IMDClient: Connection to {host}:{port} refused"
            )
        return conn

    def _await_IMD_handshake(self) -> IMDSessionInfo:
        """
        Wait for the server to send
        :attr:`~imdclient.IMDProtocol.IMDHeaderType.IMD_HANDSHAKE`, then
        determine IMD session information (including
        :attr:`~imdclient.IMDProtocol.IMDHeaderType.IMD_SESSIONINFO` for
        IMDv3).
        """
        end = ">"
        ver = None

        self._conn.settimeout(5)

        h_buf = bytearray(IMDHEADERSIZE)
        try:
            read_into_buf(self._conn, h_buf)
        except (ConnectionError, TimeoutError, Exception) as e:
            logger.debug("IMDClient: No handshake packet received: %s", e)
            raise ConnectionError(
                "IMDClient: No handshake packet received"
            ) from e

        header = IMDHeader(h_buf)

        if header.type != IMDHeaderType.IMD_HANDSHAKE:
            raise ValueError(
                f"Expected header type `IMD_HANDSHAKE`, got {header.type}"
            )

        if header.length not in IMDVERSIONS:
            # Try swapping endianness
            swapped = struct.unpack("<i", struct.pack(">i", header.length))[0]
            if swapped not in IMDVERSIONS:
                err_version = min(swapped, header.length)
                # NOTE: Add test for this
                raise ValueError(
                    f"Incompatible IMD version. Expected version in {IMDVERSIONS}, got {err_version}"
                )
            else:
                end = "<"
                ver = swapped
        else:
            ver = header.length

        sinfo = None
        if ver == 2:
            # IMD v2 does not send a configuration handshake body packet
            sinfo = IMDSessionInfo(
                version=ver,
                endianness=end,
                time=False,
                energies=True,
                box=False,
                positions=True,
                velocities=False,
                forces=False,
                wrapped_coords=False,
            )

        elif ver == 3:
            read_into_buf(self._conn, h_buf)
            header = IMDHeader(h_buf)
            if header.type != IMDHeaderType.IMD_SESSIONINFO:
                raise ValueError(
                    f"Expected header type `IMD_SESSIONINFO`, got {header.type}"
                )
            if header.length != 7:
                raise ValueError(
                    f"Expected header length 7, got {header.length}"
                )
            data = bytearray(7)
            read_into_buf(self._conn, data)
            sinfo = parse_imdv3_session_info(data, end)
            logger.debug(f"IMDClient: Received IMDv3 session info: {sinfo}")

        return sinfo

    def _trate(self, rate):
        """
        Send a trate packet to the server to set transmission rate.


        .. versionadded:: 0.3.0
        """
        trate = create_header_bytes(IMDHeaderType.IMD_TRATE, rate)
        self._conn.sendall(trate)
        logger.debug("IMDClient: Sent transmission rate %s", rate)

    def _go(self):
        """
        Send an :attr:`~imdclient.IMDProtocol.IMDHeaderType.IMD_GO` packet to
        start the simulation and begin receiving data. When
        ``continue_after_disconnect`` is set, also sends
        :attr:`~imdclient.IMDProtocol.IMDHeaderType.IMD_WAIT`.
        """
        go = create_header_bytes(IMDHeaderType.IMD_GO, 0)
        self._conn.sendall(go)
        logger.debug("IMDClient: Sent go packet to server")

        if (
            self._continue_after_disconnect is not None
            and self._imdsinfo.version == 3
        ):
            wait_behavior = (int)(not self._continue_after_disconnect)
            wait_packet = create_header_bytes(
                IMDHeaderType.IMD_WAIT, wait_behavior
            )
            self._conn.sendall(wait_packet)
            logger.debug(
                "IMDClient: Attempted to change wait behavior to %s",
                not self._continue_after_disconnect,
            )

    def _disconnect(self, *, from_signal=False):
        # MUST disconnect before stopping execution
        # if simulation already ended, this method will do nothing
        if self._disconnected:
            return
        self._disconnected = True
        try:
            try:
                self._conn.settimeout(0.5)
            except OSError:
                pass
            disconnect = create_header_bytes(IMDHeaderType.IMD_DISCONNECT, 0)
            self._conn.sendall(disconnect)
            if not from_signal:
                logger.debug("IMDClient: Disconnected from server")
        except (ConnectionResetError, BrokenPipeError, Exception) as e:
            if not from_signal:
                logger.debug(
                    "IMDProducer: Attempted to disconnect but server already "
                    "terminated the connection: %s",
                    e,
                )
        finally:
            try:
                self._conn.shutdown(socket.SHUT_RDWR)
            except OSError:
                pass
            self._conn.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.stop()
        return False


class BaseIMDProducer(threading.Thread):
    """Base class for a threaded IMD stream data reader.

    The producer reads frame data from the IMD stream and pushes it into the
    :class:`IMDFrameBuffer` from where :class:`IMDClient` makes it available to
    the user.

    Parameters
    ----------
    conn : socket.socket
        Connection object to the server
    buffer : IMDFrameBuffer
        Buffer object to hold IMD frames. If `multithreaded` is False, this
        argument is ignored
    sinfo : IMDSessionInfo
        Information about the IMD session
    n_atoms : int
        Number of atoms in the simulation
    multithreaded : bool
        If True, socket interaction will occur in a separate thread &
        frames will be buffered. Single-threaded, blocking IMDClient
        should only be used in testing
    error_queue: queue.Queue
        Queue to hold errors produced by the producer thread
    timeout : int, optional
        Timeout for the socket in seconds [``600``]

    """

    def __init__(
        self,
        conn,
        buffer,
        sinfo,
        n_atoms,
        multithreaded,
        error_queue,
        timeout=600,
        **kwargs,
    ):
        super(BaseIMDProducer, self).__init__(daemon=True)
        self._conn = conn
        self._imdsinfo = sinfo
        self._paused = False

        self.error_queue = error_queue
        # Timeout for first frame should be longer
        # than rest of frames
        self._timeout = timeout
        self._conn.settimeout(self._timeout)

        self._buf = buffer

        self._frame = 0
        self._parse_frame_time = 0

        self._n_atoms = n_atoms

        if not multithreaded:
            self._imdf = IMDFrame(n_atoms, sinfo)
        else:
            # In this case, buffer performs frame allocation
            self._imdf = None

        self._header = bytearray(IMDHEADERSIZE)

    def _parse_imdframe(self):
        raise NotImplementedError

    def _pause(self):
        raise NotImplementedError

    def _unpause(self):
        raise NotImplementedError

    def _get_imdframe(self):
        """Parses an IMD frame from the stream. Blocks until a frame is available.

        Raises
        ------
        EOFError
            If there are no more frames to read from the stream
        RuntimeError
            If an unexpected error occurs
        """
        try:
            self._parse_imdframe()
        except EOFError as e:
            logger.debug(f"IMDProducer: No more frames to read: {e}")
            raise EOFError from e
        except Exception as e:
            raise RuntimeError("An unexpected error occurred") from e

        return self._imdf

    def run(self):
        logger.debug("IMDProducer: Starting run loop")
        try:
            while True:
                with timeit() as t:
                    logger.debug("IMDProducer: Checking for pause")

                    if not self._paused:
                        logger.debug("IMDProducer: Not paused")
                        if self._buf.is_full():
                            self._pause()
                            self._paused = True

                    logger.debug("IMDProducer: Checking for unpause")

                    if self._paused:
                        logger.debug("IMDProducer: Paused")
                        # wait for socket to empty before unpausing
                        if not sock_contains_data(self._conn, 0):
                            logger.debug("IMDProducer: Checked sock for data")
                            self._buf.wait_for_space()
                            self._unpause()
                            self._paused = False

                    self._imdf = self._buf.pop_empty_imdframe()

                    logger.debug("IMDProducer: Got empty frame")

                    self._parse_imdframe()

                    self._buf.push_full_imdframe(self._imdf)

                self._frame += 1
                logger.debug(
                    "IMDProducer: Frame %d parsed in %d seconds",
                    self._frame,
                    t.elapsed,
                )
        except EOFError as e:
            # simulation ended in a way
            # that we expected
            # i.e. consumer stopped or read_into_buf didn't find
            # full token of data
            logger.debug("IMDProducer: %s", e)
            self.error_queue.put(e)
            logger.debug("IMDProducer: Simulation ended normally, cleaning up")
        except Exception as e:
            logger.debug("IMDProducer: An unexpected error occurred: %s", e)
            self.error_queue.put(e)
        finally:
            logger.debug("IMDProducer: Stopping run loop")
            # Tell consumer not to expect more frames to be added
            self._buf.notify_producer_finished()

    def _expect_header(self, expected_type, expected_value=None):
        header = self._get_header()

        if header.type != expected_type:
            raise RuntimeError(
                f"IMDProducer: Expected header type {expected_type}, got {header.type}"
            )
        # Sometimes we do not care what the value is
        if expected_value is not None and header.length != expected_value:
            if expected_type in [
                IMDHeaderType.IMD_FCOORDS,
                IMDHeaderType.IMD_VELOCITIES,
                IMDHeaderType.IMD_FORCES,
            ]:
                raise RuntimeError(
                    f"IMDProducer: Expected n_atoms value {expected_value}, got {header.length}. "
                    + "Ensure you are using the correct topology file."
                )
            else:
                raise RuntimeError(
                    f"IMDProducer: Expected header value {expected_value}, got {header.length}"
                )

    def _get_header(self):
        self._read(self._header)
        return IMDHeader(self._header)

    def _read(self, buf):
        """Wraps `read_into_buf` call to give uniform error handling which indicates end of stream"""
        try:
            read_into_buf(self._conn, buf)
            # ConnectionError: Server is definitely done sending frames, socket is closed
            # TimeoutError: Server is *likely* done sending frames.
            # BlockingIOError: Occurs when timeout is 0 in place of a TimeoutError. Server is *likely* done sending frames
            # OSError: Occurs when main thread disconnects from the server and closes the socket, but producer thread attempts to read another frame
            # Exception: Something unexpected happened
        except ConnectionError as e:
            raise EOFError("Server is definitely done sending frames") from e
        except TimeoutError as e:
            raise EOFError("Server is likely done sending frames") from e
        except BlockingIOError as e:
            raise EOFError("Server is likely done sending frames") from e
        except Exception as e:
            raise EOFError("Something unexpected happened") from e


class IMDProducerV2(BaseIMDProducer):
    """Threaded IMDv2 producer.

    SeeAlso
    -------
    :class:`BaseIMDProducer`

    """
    def __init__(
        self,
        conn,
        buffer,
        sinfo,
        n_atoms,
        multithreaded,
        error_queue,
        **kwargs,
    ):
        super(IMDProducerV2, self).__init__(
            conn, buffer, sinfo, n_atoms, multithreaded, error_queue, **kwargs
        )

        self._energies = bytearray(IMDENERGYPACKETLENGTH)
        self._positions = bytearray(12 * self._n_atoms)
        self._prev_energies = None

    def _parse_imdframe(self):
        # Not all IMDv2 implementations send energies
        # so we can't expect them

        # Even if they are sent, energies might not be sent every frame
        # cache the last energies received

        # Consume any leading energy packets first, then handle positions.
        # NOTE:
        # IMDv3 implementations define a fixed per-frame packet order, but IMDv2
        # implementations in simulation engines do not enforce ordering between
        # packet types. Under stream connectivity issues, or in rare parallel
        # execution cases in some engines (e.g. NAMD), an extra energy
        # packet can slip through before the coordinate packet. We keep
        # the last energy values seen and also warn when the leading energy packet
        # count is more than 1, since energies may then be out of sync with the
        # coordinates that follow. This behavior i.e. possible multiple consecutive
        # IMD_ENERGIES packets before coordinates is an IMDv2-only exception.
        header = self._get_header()
        leading_energies = 0
        while header.type == IMDHeaderType.IMD_ENERGIES and header.length == 1:
            self._read(self._energies)
            # A reused frame may have no energies or share the cached block.
            # Replace it so the new packet never mutates earlier frames.
            self._imdf.energies = parse_energy_bytes(
                self._energies, self._imdsinfo.endianness
            )
            self._prev_energies = self._imdf.energies

            leading_energies += 1

            header = self._get_header()

        if leading_energies == 0 or leading_energies > 1:
            logger.warning(
                f"IMDProducer: Received {leading_energies} leading IMDv2 energy packets before coordinates, energy values may be out of sync with coordinates"
            )

        if header.type == IMDHeaderType.IMD_FCOORDS:
            # check if the number of atoms is correct
            if header.length != self._n_atoms:
                raise RuntimeError(
                    f"IMDProducer: Expected n_atoms value {self._n_atoms}, got {header.length}. "
                    + "Ensure you are using the correct topology file."
                )
            # If we received positions but no energies
            # use the last energies received
            if self._prev_energies is not None:
                self._imdf.energies = self._prev_energies
            else:
                self._imdf.energies = None
            self._read(self._positions)
            np.copyto(
                self._imdf.positions,
                np.frombuffer(
                    self._positions, dtype=f"{self._imdsinfo.endianness}f"
                ).reshape((self._n_atoms, 3)),
            )
        else:
            raise RuntimeError(
                f"IMDProducer: Unexpected packet type {header.type.name}"
            )

    def _pause(self):
        logger.debug(
            "IMDProducer: Pausing simulation because buffer is almost full"
        )
        pause = create_header_bytes(IMDHeaderType.IMD_PAUSE, 0)
        try:
            self._conn.sendall(pause)
        except ConnectionResetError as e:
            # Simulation has already ended by the time we paused
            raise EOFError(
                "Simulation has already ended by the time we paused"
            ) from e
        # Edge case: pause occured in the time between server sends its last frame
        # and closing socket
        # Simulation is not actually paused but is over, but we still want to read remaining data
        # from the socket

    def _unpause(self):
        logger.debug("IMDProducer: Unpausing simulation, buffer has space")
        unpause = create_header_bytes(IMDHeaderType.IMD_PAUSE, 0)
        try:
            self._conn.sendall(unpause)
        except ConnectionResetError as e:
            # Edge case: pause occured in the time between server sends its last frame
            # and closing socket
            # Simulation was never actually paused in this case and is now over
            raise EOFError(
                "Simulation was never actually paused as pause was sent after the last frame; simulation is now over"
            ) from e
        # Edge case: pause & unpause occured in the time between server sends its last frame and closing socket
        # in this case, the simulation isn't actually unpaused but over


class IMDProducerV3(BaseIMDProducer):
    """Threaded IMDv3 producer.

    SeeAlso
    -------
    :class:`BaseIMDProducer`
    """    
    def __init__(
        self,
        conn,
        buffer,
        sinfo,
        n_atoms,
        multithreaded,
        error_queue,
        **kwargs,
    ):
        super(IMDProducerV3, self).__init__(
            conn,
            buffer,
            sinfo,
            n_atoms,
            multithreaded,
            error_queue,
            **kwargs,
        )
        # The body of an x/v/f packet should contain
        # (4 bytes per float * 3 atoms * n_atoms) bytes
        xvf_bytes = 12 * n_atoms
        if self._imdsinfo.energies:
            self._energies = bytearray(IMDENERGYPACKETLENGTH)
        if self._imdsinfo.time:
            self._time = bytearray(IMDTIMEPACKETLENGTH)
        if self._imdsinfo.box:
            self._box = bytearray(IMDBOXPACKETLENGTH)
        if self._imdsinfo.positions:
            self._positions = bytearray(xvf_bytes)
        if self._imdsinfo.velocities:
            self._velocities = bytearray(xvf_bytes)
        if self._imdsinfo.forces:
            self._forces = bytearray(xvf_bytes)

    def _pause(self):
        logger.debug(
            "IMDProducer: Pausing simulation because buffer is almost full"
        )
        pause = create_header_bytes(IMDHeaderType.IMD_PAUSE, 0)
        try:
            self._conn.sendall(pause)
        except ConnectionResetError as e:
            # Simulation has already ended by the time we paused
            raise EOFError(
                "Simulation has already ended by the time we paused"
            ) from e
        # Edge case: pause occured in the time between server sends its last frame
        # and closing socket
        # Simulation is not actually paused but is over, but we still want to read remaining data
        # from the socket

    def _unpause(self):
        logger.debug("IMDProducer: Unpausing simulation, buffer has space")
        unpause = create_header_bytes(IMDHeaderType.IMD_RESUME, 0)
        try:
            self._conn.sendall(unpause)
        except ConnectionResetError as e:
            # Edge case: pause occured in the time between server sends its last frame
            # and closing socket
            # Simulation was never actually paused in this case and is now over
            raise EOFError(
                "Simulation was never actually paused as pause was sent after the last frame; simulation is now over"
            ) from e
        # Edge case: pause & unpause occured in the time between server sends its last frame and closing socket
        # in this case, the simulation isn't actually unpaused but over

    def _parse_imdframe(self):
        if self._imdsinfo.time:
            self._expect_header(IMDHeaderType.IMD_TIME, expected_value=1)
            # use header buf to hold time data sicnce it is also
            # 8 bytes
            self._read(self._time)
            t = IMDTime(self._time, self._imdsinfo.endianness)
            self._imdf.dt = t.dt
            self._imdf.time = t.time
            self._imdf.step = t.step

            logger.debug(
                f"IMDProducer: Time: {self._imdf.time}, dt: {self._imdf.dt}, step: {self._imdf.step}"
            )
        if self._imdsinfo.energies:
            self._expect_header(IMDHeaderType.IMD_ENERGIES, expected_value=1)
            self._read(self._energies)
            self._imdf.energies.update(
                parse_energy_bytes(self._energies, self._imdsinfo.endianness)
            )
        if self._imdsinfo.box:
            self._expect_header(IMDHeaderType.IMD_BOX, expected_value=1)
            self._read(self._box)
            self._imdf.box = parse_box_bytes(
                self._box, self._imdsinfo.endianness
            )
        if self._imdsinfo.positions:
            self._expect_header(
                IMDHeaderType.IMD_FCOORDS, expected_value=self._n_atoms
            )
            self._read(self._positions)
            np.copyto(
                self._imdf.positions,
                np.frombuffer(
                    self._positions, dtype=f"{self._imdsinfo.endianness}f"
                ).reshape((self._n_atoms, 3)),
            )
        if self._imdsinfo.velocities:
            self._expect_header(
                IMDHeaderType.IMD_VELOCITIES, expected_value=self._n_atoms
            )
            self._read(self._velocities)
            np.copyto(
                self._imdf.velocities,
                np.frombuffer(
                    self._velocities, dtype=f"{self._imdsinfo.endianness}f"
                ).reshape((self._n_atoms, 3)),
            )
        if self._imdsinfo.forces:
            self._expect_header(
                IMDHeaderType.IMD_FORCES, expected_value=self._n_atoms
            )
            self._read(self._forces)
            np.copyto(
                self._imdf.forces,
                np.frombuffer(
                    self._forces, dtype=f"{self._imdsinfo.endianness}f"
                ).reshape((self._n_atoms, 3)),
            )


class IMDFrameBuffer:
    """Buffer for IMD frames

    Acts as interface between producer (:class:`IMDProducer`) and consumer
    (:class:`IMDClient`) threads when IMDClient runs in multithreaded mode.

    Parameters
    ----------
    imdsinfo : IMDSessionInfo
        Information about the IMD session
    n_atoms : int
        Number of atoms in the simulation
    buffer_size : int, optional
        Size of the buffer in bytes [``10MB``]
    pause_empty_proportion : float, optional
        Lower threshold proportion of the buffer's IMDFrames that are empty
        before the simulation is paused [``0.25``]
    unpause_empty_proportion : float, optional
        Proportion of the buffer's IMDFrames that must be empty
        before the simulation is unpaused [``0.5``]

    """

    def __init__(
        self,
        imdsinfo,
        n_atoms,
        buffer_size=(10 * 1024**2),
        pause_empty_proportion=0.25,
        unpause_empty_proportion=0.5,
        **kwargs,
    ):
        # Syncing reader and producer
        self._producer_finished = False
        self._consumer_finished = False

        self._prev_empty_imdf = None

        self._empty_q = queue.Queue()
        self._full_q = queue.Queue()
        self._empty_imdf_avail = threading.Condition(threading.Lock())
        self._full_imdf_avail = threading.Condition(threading.Lock())

        if pause_empty_proportion < 0 or pause_empty_proportion > 1:
            raise ValueError("pause_empty_proportion must be between 0 and 1")
        self._pause_empty_proportion = pause_empty_proportion
        if unpause_empty_proportion < 0 or unpause_empty_proportion > 1:
            raise ValueError("unpause_empty_proportion must be between 0 and 1")
        self._unpause_empty_proportion = unpause_empty_proportion

        if buffer_size <= 0:
            raise ValueError("Buffer size must be positive")
        # Allocate IMDFrames with all of xvf present in imdsinfo
        # even if they aren't sent every frame. Can be optimized if needed
        imdf_memsize = imdframe_memsize(n_atoms, imdsinfo)
        self._total_imdf = buffer_size // imdf_memsize
        logger.debug(
            f"IMDFrameBuffer: Total IMDFrames allocated: {self._total_imdf}"
        )
        if self._total_imdf == 0:
            raise ValueError(
                "Buffer size is too small to hold a single IMDFrame"
            )
        for i in range(self._total_imdf):
            self._empty_q.put(IMDFrame(n_atoms, imdsinfo))

        # Timing for analysis
        self._t1 = None
        self._t2 = None

        self._frame = 0

    def is_full(self):
        logger.debug("IMDFrameBuffer: Checking if full")
        if (
            self._empty_q.qsize() / self._total_imdf
            <= self._pause_empty_proportion
        ):
            return True

        logger.debug(
            f"IMDFrameBuffer: Full frames: {self._full_q.qsize()}/{self._total_imdf}"
        )
        return False

    def wait_for_space(self):
        logger.debug("IMDProducer: Waiting for space in buffer")

        # Before acquiring the lock, check if we can return immediately
        if (
            self._empty_q.qsize() / self._total_imdf
            >= self._unpause_empty_proportion
        ) and not self._consumer_finished:
            return
        try:
            with self._empty_imdf_avail:
                while (
                    self._empty_q.qsize() / self._total_imdf
                    < self._unpause_empty_proportion
                ) and not self._consumer_finished:
                    logger.debug("IMDProducer: Waiting...")
                    logger.debug(
                        f"IMDProducer: consumer_finished: {self._consumer_finished}"
                    )
                    self._empty_imdf_avail.wait(timeout=0.1)

            logger.debug(
                "IMDProducer: Got space in buffer or consumer finished"
            )

            if self._consumer_finished:
                logger.debug("IMDProducer: Noticing consumer finished")
                raise EOFError("Consumer has finished")
        except Exception as e:
            logger.debug(f"IMDProducer: Error waiting for space in buffer: {e}")
            raise RuntimeError("Error waiting for space in buffer") from e

    def pop_empty_imdframe(self):
        logger.debug("IMDProducer: Getting empty frame")

        # If there are empty frames available, don't wait
        if self._empty_q.qsize() and not self._consumer_finished:
            return self._empty_q.get()

        # If there are no empty frames available, wait for one
        with self._empty_imdf_avail:
            while self._empty_q.qsize() == 0 and not self._consumer_finished:
                self._empty_imdf_avail.wait(timeout=0.1)

        if self._consumer_finished:
            logger.debug("IMDProducer: Noticing consumer finished")
            raise EOFError("Consumer has finished")

        return self._empty_q.get()

    def push_full_imdframe(self, imdf):
        # If the full q is empty, the consumer is waiting
        # and needs to be awakened
        self._full_q.put(imdf)
        with self._full_imdf_avail:
            self._full_imdf_avail.notify()

    def pop_full_imdframe(self):
        """Put empty_ts in the empty_q and get the next full timestep"""
        if self._consumer_finished:
            logger.debug("IMDFrameBuffer(Consumer): Consumer finished")
            raise EOFError("Consumer has finished")

        # Start timer- one frame of analysis is starting (including removal
        # from buffer)
        self._t1 = self._t2
        self._t2 = time.time()

        # Return the processed IMDFrame
        if self._prev_empty_imdf is not None:
            self._empty_q.put(self._prev_empty_imdf)
            with self._empty_imdf_avail:
                self._empty_imdf_avail.notify()

        # Get the next IMDFrame
        imdf = None
        if self._full_q.qsize() and not self._consumer_finished:
            imdf = self._full_q.get()
        else:
            with self._full_imdf_avail:
                while (
                    self._full_q.qsize() == 0
                    and not self._producer_finished
                    and not self._consumer_finished
                ):
                    self._full_imdf_avail.wait(timeout=0.1)

            if self._consumer_finished:
                logger.debug("IMDFrameBuffer(Consumer): Consumer finished")
                raise EOFError("Consumer has finished")

            if self._producer_finished and self._full_q.qsize() == 0:
                logger.debug("IMDFrameBuffer(Consumer): Producer finished")
                raise EOFError("Producer has finished")

            imdf = self._full_q.get()

        self._prev_empty_imdf = imdf

        if self._t1 is not None:
            logger.debug(
                f"IMDFrameBuffer(Consumer): Frame #{self._frame} analyzed in {self._t2 - self._t1} seconds"
            )
        self._frame += 1

        return imdf

    def notify_producer_finished(self):
        self._producer_finished = True
        with self._full_imdf_avail:
            self._full_imdf_avail.notify_all()

    def notify_consumer_finished(self, *, from_signal=False):
        self._consumer_finished = True
        for cond in (self._empty_imdf_avail, self._full_imdf_avail):
            if from_signal:
                if cond.acquire(blocking=False):
                    try:
                        cond.notify_all()
                    finally:
                        cond.release()
            else:
                with cond:
                    cond.notify_all()


class IMDFrame:
    """One simulation frame received over an IMD connection.

    :class:`IMDFrame` is the value returned by
    :meth:`IMDClient.get_imdframe`. Which attributes are present depends on the
    negotiated :class:`~imdclient.IMDProtocol.IMDSessionInfo`: fields that the
    engine did not offer for the session are set to ``None``. Available array
    attributes are pre-allocated and then filled in-place each frame.

    Typical consumer loop for extracting the streamed data into ``frame``::

        client = IMDClient(host, port, n_atoms=n_atoms)
        while True:
            try:
                frame = client.get_imdframe()
            except EOFError:
                break
            # use frame.time, frame.positions, frame.energies, ...

    .. rubric:: Frame reuse

    In the default multithreaded mode, frame objects are pooled by
    :class:`IMDFrameBuffer`. The next :meth:`~IMDClient.get_imdframe` call
    returns the previous frame to the free slots; do not use it after that.
    The producer overwrites it only when that slot is needed for new data,
    after slots that were already free.

    With ``multithreaded=False`` there is no buffer. Each call fills the same
    :class:`IMDFrame` in place, so the previous contents are gone after the
    next call. Copy any data you need to keep
    (e.g. ``frame.positions.copy()``).

    .. rubric:: Units
    
    MD engines send payloads in fixed units (see :doc:`protocol_v3`):

    ===========  =====================
    Quantity     Unit
    ===========  =====================
    Length       Å
    Velocity     Å/ps
    Force        kJ mol⁻¹ Å⁻¹
    Time         ps
    Energy       kJ/mol
    Temperature  K (absolute)
    ===========  =====================

    .. attention::
        IMDv2 engines may use engine-native units for *Energy*; interpret those 
        values accordingly.

    .. rubric:: Integration step
    
    Prefer :attr:`step` from the time packet (64-bit) over ``energies["step"]`` 
    (32-bit, carried for IMDv2 compatibility). See the energies packet notes in 
    :doc:`protocol_v3` for more details.

    Parameters
    ----------
    n_atoms : int
        Number of atoms expected in coordinate / velocity / force arrays.
        Must match the topology used with the live simulation.
    imdsinfo : IMDSessionInfo
        Session flags from the handshake that decide which attributes are
        allocated versus left as ``None``.

    Attributes
    ----------
    time : float or None
        Current simulation time in ps (IMDv3). ``None`` if the session has no
        time packets (typical for IMDv2).
    dt : float or None
        Integrator time step in ps (IMDv3). ``None`` if time packets are
        absent.
    step : int or float or None
        Current integration step from the time packet (IMDv3, 64-bit when 
        transmitted). ``None`` if time packets are absent. 
        Initialized to ``0.0`` before the first frame is parsed.
    energies : dict or None
        Energy block for this frame, or ``None`` if the session does not send
        energies. After parsing, keys are:

        * ``step`` (*int*): integration step (int32 when transmitted; prefer
          :attr:`step` for IMDv3 analysis)
        * ``temperature`` (*float*): absolute temperature
        * ``total_energy`` (*float*): total energy
        * ``potential_energy`` (*float*): potential energy
        * ``van_der_waals_energy`` (*float*): van der Waals energy.
        * ``coulomb_energy`` (*float*): Coulomb / electrostatic energy
        * ``bonds_energy`` (*float*): bond energy
        * ``angles_energy`` (*float*): angle energy
        * ``dihedrals_energy`` (*float*): dihedral energy
        * ``improper_dihedrals_energy`` (*float*): improper dihedral energy

        Under IMDv2, energies may be omitted on some frames; the producer then
        reuses the last received block when possible, or sets :attr:`energies`
        to ``None`` if none has been seen yet.
    box : ndarray or None
        Triclinic box vectors as a ``(3, 3)`` ``float32`` array, or ``None``
        if box packets are not part of the session. Layout matches the IMDv3
        box packet (three cell vectors).
    positions : ndarray or None
        Atomic coordinates as ``(n_atoms, 3)`` ``float32``, or ``None`` if
        coordinates are not sent. Values are in Å. Whether
        coordinates are wrapped is indicated by the session's
        ``wrapped_coords`` flag from :meth:`IMDClient.get_imdsessioninfo`.
    velocities : ndarray or None
        Atomic velocities as ``(n_atoms, 3)`` ``float32``, or ``None`` if not
        sent. IMDv3 unit: Å/ps.
    forces : ndarray or None
        Atomic forces as ``(n_atoms, 3)`` ``float32``, or ``None`` if not
        sent. IMDv3 unit: kJ mol⁻¹ Å⁻¹.

    See Also
    --------
    IMDClient.get_imdframe : Obtain the next frame from a live connection.
    IMDClient.get_imdsessioninfo : Inspect which fields the session provides.
    IMDFrameBuffer : Multithreaded frame pool that recycles these objects.
    """

    def __init__(self, n_atoms, imdsinfo):
        if imdsinfo.time:
            self.time = 0.0
            self.dt = 0.0
            self.step = 0.0
        else:
            self.time = None
            self.dt = None
            self.step = None
        if imdsinfo.energies:
            self.energies = {
                "step": 0,
                "temperature": 0.0,
                "total_energy": 0.0,
                "potential_energy": 0.0,
                "van_der_waals_energy": 0.0,
                "coulomb_energy": 0.0,
                "bonds_energy": 0.0,
                "angles_energy": 0.0,
                "dihedrals_energy": 0.0,
                "improper_dihedrals_energy": 0.0,
            }
        else:
            self.energies = None
        if imdsinfo.box:
            self.box = np.empty((3, 3), dtype=np.float32)
        else:
            self.box = None
        if imdsinfo.positions:
            self.positions = np.empty((n_atoms, 3), dtype=np.float32)
        else:
            self.positions = None
        if imdsinfo.velocities:
            self.velocities = np.empty((n_atoms, 3), dtype=np.float32)
        else:
            self.velocities = None
        if imdsinfo.forces:
            self.forces = np.empty((n_atoms, 3), dtype=np.float32)
        else:
            self.forces = None


def imdframe_memsize(n_atoms, imdsinfo) -> int:
    """
    Calculate the memory size of an IMDFrame in bytes
    """
    memsize = 0
    if imdsinfo.time:
        memsize += 8 * 3
    if imdsinfo.energies:
        memsize += 4 * 10
    if imdsinfo.box:
        memsize += 4 * 9
    if imdsinfo.positions:
        memsize += 4 * 3 * n_atoms
    if imdsinfo.velocities:
        memsize += 4 * 3 * n_atoms
    if imdsinfo.forces:
        memsize += 4 * 3 * n_atoms

    return memsize
