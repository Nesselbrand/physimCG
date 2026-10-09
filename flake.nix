{
  description = "PhysSim development shell";

  inputs = {
    nixpkgs.url = "github:nixos/nixpkgs/nixos-unstable";
  };

  outputs =
    {
      self,
      nixpkgs,
    }:
    let
      system = "x86_64-linux";

      pkgs = import nixpkgs {
        inherit system;
        config = {
          allowUnfree = true;
        };
      };

    in
    {
      devShells.${system}.default =
        pkgs.mkShell.override
          {
            stdenv = pkgs.overrideCC pkgs.stdenv pkgs.gcc13;
          }
          {

            packages = [
              # C++ Toolchain
              pkgs.gcc13
              pkgs.cmake
              pkgs.ninja
              pkgs.git
              pkgs.pkg-config
              pkgs.ccache

              # GL
              pkgs.libGL
              pkgs.libGLU
              pkgs.glfw
              pkgs.glew

              # Wayland + X11 (for GLFW)
              pkgs.wayland
              pkgs.wayland-scanner
              pkgs.wayland-protocols
              pkgs.libxkbcommon
              pkgs.libx11
              pkgs.libxrandr
              pkgs.libxinerama
              pkgs.libxcursor
              pkgs.libxi
              pkgs.libffi
            ];

            shellHook = ''
                        # ccache
              export CCACHE_DIR="$HOME/.cache/ccache"
              export CMAKE_C_COMPILER_LAUNCHER=ccache
              export CMAKE_CXX_COMPILER_LAUNCHER=ccache

              # Runtime libraries
              # This ensures the dynamic linker can find stuff
              export LD_LIBRARY_PATH="${
                pkgs.lib.makeLibraryPath [
                  pkgs.wayland
                  pkgs.libx11
                  pkgs.libxkbcommon
                  pkgs.glew
                  pkgs.glfw
                ]
              }:$LD_LIBRARY_PATH"

              export OPENGL_INCLUDE_DIR="${pkgs.libGL.dev}/include"

              echo ""
              echo "  PhysSim dev shell"
              echo ""
              echo "  cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release"
            '';
          };
    };
}
