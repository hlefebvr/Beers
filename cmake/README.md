# Building Beers with CMake

*Contents*

- [Building Beers with CMake](#building-beers-with-cmake)
  - [Introduction](#introduction)
  - [Requirement](#requirement)
  - [Supported compilers](#supported-compilers)
- [Build](#build)
  - [Install](#install)
  - [Windows](#windows)
- [CMake Options](#cmake-options)
- [Using libbeers in your CMake project](#using-libbeers-in-your-cmake-project)

## Introduction

Beers is built from source using CMake: <http://www.cmake.org/>. CMake works by generating native Makefiles or build projects that can be used in the compiler environment of your choice.

An installed `libbeers` can be used from another CMake project (below).

## Requirement
You'll need:

* `CMake >= 3.15`.
* A C++17 compiler

## Supported compilers

Here is a list of the supported compilers:

* Clang `clang`
* GNU `g++`
* Intel `icc`
* Microsoft `MSVC`

# Build

To build the C++ library and executable run

``` bash
cd Beers
cmake -S. -B build
cmake --build build --parallel
```

This builds the library `libbeers` and the `beers` executable in the `build` directory. To perform a quick test to see whether the compilation was successful, run `ctest` from within the build folder.

``` bash
ctest
```

On Windows, the configuration type must be specified:
``` bash
ctest -C Release
```

The default compiler on Windows is MSVC, to use `mingw64` some additional cmake flags are required:
``` bash
cmake -D CMAKE_CXX_COMPILER=g++ -D CMAKE_C_COMPILER=gcc -G "MinGW Makefiles" -S. -B build
```

## Install

The default installation location may need administrative
permissions. To install, after building and testing, run

``` bash
cmake --install build
```

form the root directory.

To install in a specified installation directory run CMake with the
`CMAKE_INSTALL_PREFIX` flag set:

``` bash
cmake -S. -B build -DCMAKE_INSTALL_PREFIX=/path/to/beers_install
cmake --build build --parallel
cmake --install build
```

## Windows

By default, CMake builds the debug version of the binaries. These are generated in a directory `Debug`. To build a release version, add the option `--config Release`

```shell
    cmake -S . -B build
    cmake --build build --config Release
```

It is also possible to specify a specific Visual studio version to build with:
```shell
    cmake -G "Visual Studio 17 2022" -S . -B build
    cmake --build build
```

When building under Windows, some extra options are available.  One is building a 32 bit version or a 64 bit version. The default build is 64 bit. To build 32 bit, the following commands can be used from the repository root:

```shell
    cmake -A Win32 -S . -B buildWin32
    cmake --build buildWin32
```

Another thing specific for windows is the calling convention, particularly important for the dynamic library (dll). The default calling convention in windows is cdecl calling convention, however, dlls are most often compiled with stdcall. Most applications which expect stdcall, can't access dlls with cdecl and vice versa. To change the default calling convention from cdecl to stdcall the following option can be added
```shell
    cmake -DSTDCALL=ON -S . -B build
    cmake --build build
```

<!-- An extra note. With the legacy `-DFAST_BUILD=OFF`, under windows the build dll is called `beers.dll` however the exe expects `libbeers.dll` so a manual copy of `beers.dll` to `libbeers.dll` is needed. Of course all above options can be combined with each other. -->

# CMake Options

There are several options that can be passed to CMake to modify how the code
is built.<br>
To set these options and parameters, use `-D<Parameter_name>=<value>`.

All CMake options are passed at configure time, i.e., by running <br>
`cmake -S. -B<your_chosen_build_directory> -DOPTION_ONE=ON -DOPTION_TWO=OFF ...` <br>
before running `cmake --build <your_chosen_build_directory>`<br>

For example, to generate build files in a new
subdirectory called 'build', run:

```shell
cmake -S. -Bbuild
```
and then build with:

```shell
cmake --build build
```

Following is a list of available options:
| CMake Option | Default Value | Note |
|:-------------|:--------------|:-----
| `CMAKE_BUILD_TYPE` | Release | see CMake documentation [here](https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html) |
| `BUILD_SHARED_LIBS` | ON(*) |  Build shared libraries (.so or .dyld). * OFF by default on Windows |
| `BUILD_CXX` | ON | Build C++ |
| `ZLIB` | ON | Use ZLIB if available |
| `ALL_TESTS` | OFF | Run unit tests and extended instance test set |

<!-- Following is a list of available options, for the full list run:

```shell
cmake -S. -Bbuild -LH
``` -->

An installed `libbeers` can be used from other CMake-based projects.

# Using libbeers in your CMake project

If Beers is installed on your system, `find_package()` includes the library in your C++ CMake project.

```
project(LOAD_BEERS LANGUAGES CXX)

set(beers_DIR path_to_beers_install/lib/cmake/beers)

find_package(beers REQUIRED)

add_executable(main main.cpp)
target_link_libraries(main beers::beers)
```

The line
```
set(beers_DIR path_to_beers_install/lib/cmake/beers)
```
adds the installation path to `beers_DIR`. This is equivalent to building this project with
``` bash
cmake -Dbeers_DIR=path_to_beers_install/lib/cmake/beers ..
```
