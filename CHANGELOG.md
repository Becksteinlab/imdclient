# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

<!--
The rules for this file:
  * entries are sorted newest-first.
  * summarize sets of changes - don't reproduce every git log comment here.
  * don't ever delete anything.
  * keep the format consistent:
    * do not use tabs but use spaces for formatting
    * 79 char width
    * YYYY-MM-DD date format (following ISO 8601)
  * accompany each entry with github issue/PR number (Issue #xyz)
-------------------------------------------------------------------------------
-->

## [Unreleased]
### Authors
@M4aXim @itsaryanchauhan @ShuShuKing

### Fixed
* Fix hang in IPython and Jupyter when interrupting a live IMD stream with
  ``CTRL+C`` or kernel interrupt, and restore signal and Jupyter kernel hooks
  on client shutdown (Issue #173).
* Fix IMDClient startup in terminal IPython when no Jupyter kernel is
  present (Issue #169, PR #172).
* Accept IMDv2 energy packets that arrive after coordinate-only frames
  without changing the energy block carried by earlier frames (Issue #170,
  PR #171).

## [v0.3.0] - 2026-12-04
### Authors
@ljwoods2 @amruthesht @orbeckst

### Added
* IMDv2 streaming support in :class:`~imdclient.IMDClient.IMDClient` (alongside
  existing IMDv3) (#140, PR #141)
* ``transmission_rate`` keyword: send ``IMD_TRATE`` after handshake on IMDv2
  (needed for GROMACS v2 frame interval; optional on LAMMPS/NAMD where
  transmission rate is set in the input deck) (#143, PR #141)
* Docker integration tests for IMDv2 with GROMACS, LAMMPS, and NAMD compatible
  with imdv2-only builds (#140, PR #141)
* IMDv2 usage page (``usage_v2``) (PR #141)
* imdclient logo and theme colors (PR #159)
* Added citation for the JCTC paper
  (DOI 10.1021/acs.jctc.6c01055) in ``CITATION.cff``, the README,
  and the documentation (Issue #154, PR #165)

### Changed
* ``continue_after_disconnect`` raises :class:`ValueError` for IMDv2
  connections (IMDv3-only feature) (PR #141)
* energy key "van_der_walls_energy" now correctly named "van_der_waals_energy"
  (#161)
* API documentation for :class:`~imdclient.IMDClient.IMDFrame`, IMD
  packet types, source-install instructions, and some
  :class:`~imdclient.IMDClient.IMDClient` parameters (PR #162)
* Tests now also install the h5py package (not installed by the MDAnalysis PyPI
  package by default but needed to run imdclient tests) (PR #167)

### Fixed
* NAMD integration tests: convert force DCD reference from kcal/(mol·Å) to
  kJ/(mol·Å) to match IMDv3 streamed units (PR #141)
* Simulation container logs captured in engine integration tests when engines
  fail to start (PR #141)
* `IMDServer.disconnect` call now properly sends EOF to client in all cases (PR
  #149, see also MDAnalysis/mdanalysis#5442)

## [v0.2.4] - 2026-07-13
### Authors
@orbeckst @amruthesht

### Changed
* support Python 3.11--3.14 following SPEC0 (#124)
* timeout default value changed to 600s (was 5s) so that stream from a running
  simulation is not prematurely killed with infrequent updates (#111)

### Added
* improved error propagation and chaining (PR #120)
* warn if timeout < 1s (overly optimistic) (Issue #111, PR #120)


## [v0.2.3] - 2025-11-08
### Authors
@ljwoods2

### Changed

### Added

### Fixed
* Changed signal handler method to accept arbitrary args to prevent
  error being raised in new jupyter version (Issue #116, PR #117)
* Removed timeout changes during pause/resume for IMDv2 and IMDv3
  (Issue #96, PR #118)

### Deprecated
<!-- Soon-to-be removed features -->

### Removed
<!-- Removed features -->


## [v0.2.2] - 2025-07-20
### Authors
@hmacdope

### Changed

### Added

### Fixed
* removed a stray binary file that prevented conda-forge packaging (#103)

### Deprecated
<!-- Soon-to-be removed features -->

### Removed
<!-- Removed features -->



## [v0.2.1] - 2025-07-20
### Authors
@orbeckst

### Changed
* manual tests (tests/hpc_testing) were moved to docs/hpc_testing and are
  not included in the packaged distribution (issue #98, PR #100)

### Added

### Fixed
* updated license string in package metadata (issue #97)

### Deprecated
<!-- Soon-to-be removed features -->

### Removed
<!-- Removed features -->


## [v0.2.0] - 2025-07-18

**Breaking change**: The removal of the IMDReader and the associated
streaming analysis functionality will *break code* (see issue
#53). The IMDReader is being integrated into MDAnalysis and should be
available in MDAnalysis release 2.10.0.

### Authors
<!-- GitHub usernames of contributors to this release -->
@amruthesht @ljwoods2 @hmacdope @jaclark5 @orbeckst

### Changed
<!-- Changes in existing functionality -->
* IMDReader removed from imdclient by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/54 (issue #53)
* added support for Python 3.13 (issue #90)

### Added
<!-- New added features -->
* Updated installation instructions by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/74
* MD engine links updated in IMDClient documentation by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/73
* Testing: Parse input files for DT when not in traj by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/71

### Fixed
<!-- Bug fixes -->
* updated deployment workflow to use latest pypa/gh-action-pypi-publish@v1.12.4 action (PR #78)


### Deprecated
<!-- Soon-to-be removed features -->

### Removed
<!-- Removed features -->



## [v0.1.5-alpha] - 2025-06-24

### Authors
<!-- GitHub usernames of contributors to this release -->
@orbeckst @amruthesht @hcho38 @ljwoods2

### Added
<!-- New added features -->
* NAMD Testing with private image + Docs by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/46
* Lammps usage docs by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/49
* Instructions for various namd builds by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/51
* chore: added client.py files and cleaned uo output data from examples by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/52
* add codecov token to workflow by @orbeckst in https://github.com/Becksteinlab/imdclient/pull/60
* add sphinx.configuration for RTD by @orbeckst in https://github.com/Becksteinlab/imdclient/pull/62
* Updated CHANGELOG based on the release notes of IMDClient by @hcho38 in https://github.com/Becksteinlab/imdclient/pull/67
* `IMD_TIME` packet definitions modified by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/68

### Changed
<!-- Changes in existing functionality -->
* Run all simulation enegine tests regardless of failed tests by @amruthesht in https://github.com/Becksteinlab/imdclient/pull/69



## [v0.1.4] - 2024-12-13

### Authors
<!-- GitHub usernames of contributors to this release -->
@ljwoods2 @hcho38

### Added
<!-- New added features -->
* Simulation engine GPU + MPI testing by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/21
* Add continue_after_disconnect option (wait packet implementation) by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/44
* Reader test by @hcho38 in https://github.com/Becksteinlab/imdclient/pull/16


## [v0.1.3] - 2024-11-29

### Authors
<!-- GitHub usernames of contributors to this release -->
@ljwoods2 @orbeckst

### Added
<!-- New added features -->
* Docker by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/30

### Fixed
<!-- Bug fixes -->
* Better error messages, Context manager by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/34

### Changed
<!-- Changes in existing functionality -->
* Renamed IMDREADER to IMD by @orbeckst in https://github.com/Becksteinlab/imdclient/pull/38


## [v0.1.2] - 2024-10-28

### Authors
<!-- GitHub usernames of contributors to this release -->
@ljwoods2

### Added
<!-- New added features -->
* Wait flag writeup by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/28

### Fixed
<!-- Bug fixes -->
* URI, Docstring fixes by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/29


## [v0.1.1] - 2024-10-14

### Authors
<!-- GitHub usernames of contributors to this release -->
@ljwoods2

### Changed
<!-- Changes in existing functionality -->
* Changed license from MIT to GPLv3 for compatibility with MDAnalysis by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/25


## [v0.1.0] - 2024-10-13

### Authors
<!-- GitHub usernames of contributors to this release -->
@ljwoods2 @hcho38

### Added
<!-- New added features -->
* New order by @hcho38 in https://github.com/Becksteinlab/imdclient/pull/14
* Manual integration test tool by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/18
* Installation instructions by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/19
* New protocol writeup by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/17
* Stackable, streamable analysis by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/20
* Prepare CI for 0.1.0 release by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/22

### Fixed
<!-- Bug fixes -->
* StreamReaderBase, GROMACS fixes by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/15

### Changed
<!-- Changes in existing functionality -->
* LAMMPS updates by @ljwoods2 in https://github.com/Becksteinlab/imdclient/pull/13
