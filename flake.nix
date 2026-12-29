{
  description = "geoforge: procedural worlds you can edit at any layer";

  inputs = {
    bloomery.url = "github:actionable-work/bloomery";
    nixpkgs.follows = "bloomery/nixpkgs";
  };

  outputs = {
    nixpkgs,
    bloomery,
    ...
  }:
    bloomery.mkFlake {
      inherit nixpkgs;
      root = ./.;
      systems = ["x86_64-linux" "aarch64-linux" "aarch64-darwin"];
      overrides = {
        geoforge-pipeline.test.parallelIntegrationTests = false;
        geoforge-strokes.test.parallelIntegrationTests = false;
      };
      extraOutputs = {
        eachSystem,
        perSystemWorkspace,
      }: {
        checks = eachSystem (system: let
          workspace = perSystemWorkspace.${system};
          geoforge = "${workspace.packages.geoforge}/bin/geoforge";
          viewer = "${workspace.packages.geoforge-viewer}/bin/geoforge-viewer";
        in {
          # The viewer's page in a browser: universe 42, its default world generated, one
          # fictional material listed.
          "viewer:playwright" = workspace.playwrightTest {
            name = "geoforge-viewer-playwright";
            src = ./packages/playwright/viewer;
            serverCommand = "d=$TMPDIR/universe && ${geoforge} new $d --width 256 && cp source/exotics.toml $d/ && ${geoforge} generate $d && exec ${viewer} $d --port $PORT";
            serverTimeout = 180000;
            testTimeout = 60000;
            # They share one universe, which some of them change.
            workers = 1;
          };
        });
      };
    };
}
