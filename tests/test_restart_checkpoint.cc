#include "../Optimizers/RestartCheckpoint.hpp"

#include <Kokkos_Core.hpp>

#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int status = EXIT_FAILURE;
  {
    try
      {
        topd2::RestartCheckpointData data;
        data.identity = "fixture-identity";
        data.subdivisions_x = 2;
        data.subdivisions_y = 2;
        data.completed_updates = 1;
        data.initial_objective = 4.5;
        data.design = {0.4, 0.5, 0.6, 0.7};
        data.mma_state.initialized = true;
        data.mma_state.asymptote_lower = {0.0, 0.1, 0.2, 0.3};
        data.mma_state.asymptote_upper = {1.0, 1.1, 1.2, 1.3};
        data.mma_state.previous_design = {0.3, 0.4, 0.5, 0.6};
        data.mma_state.older_design = {0.2, 0.3, 0.4, 0.5};
        data.history.push_back({0, 4.5, 0.4, 0.0, "RAMP", 0.0, 0.0, 0.75});
        data.history.push_back({1, 3.5, 0.4, 0.1, "RAMP", 0.0, 0.0, 0.25});
        data.linear_solves.push_back({1, 1, "updated_design", 12,
                                      1e-10, 0.01, 0.02});
        const auto path = std::filesystem::temp_directory_path() /
                          "topd2-restart-checkpoint-test.bin";
        topd2::write_restart_checkpoint(path, data);
        const auto restored = topd2::read_restart_checkpoint(
          path, "fixture-identity", 2, 2);

        if (restored.completed_updates != data.completed_updates ||
            restored.initial_objective != data.initial_objective ||
            restored.design != data.design ||
            restored.mma_state.asymptote_lower !=
              data.mma_state.asymptote_lower ||
            restored.mma_state.asymptote_upper !=
              data.mma_state.asymptote_upper ||
            restored.mma_state.previous_design !=
              data.mma_state.previous_design ||
            restored.mma_state.older_design != data.mma_state.older_design ||
            restored.history.size() != 2 || restored.linear_solves.size() != 1)
          throw std::runtime_error("checkpoint round trip changed stored state");

        bool identity_rejected = false;
        try
          {
            topd2::read_restart_checkpoint(path, "wrong-identity", 2, 2);
          }
        catch (const std::exception &)
          {
            identity_rejected = true;
          }
        if (!identity_rejected)
          throw std::runtime_error("checkpoint identity mismatch was accepted");

        const auto bad_version_path = path.string() + ".bad-version";
        std::filesystem::copy_file(path, bad_version_path,
                                   std::filesystem::copy_options::overwrite_existing);
        {
          std::fstream file(bad_version_path,
                            std::ios::binary | std::ios::in | std::ios::out);
          const std::uint32_t unsupported_version = 99;
          file.seekp(8);
          file.write(reinterpret_cast<const char *>(&unsupported_version),
                     sizeof(unsupported_version));
          if (!file)
            throw std::runtime_error("failed to prepare incompatible-version fixture");
        }
        bool version_rejected = false;
        try
          {
            topd2::read_restart_checkpoint(bad_version_path,
                                           "fixture-identity", 2, 2);
          }
        catch (const std::exception &error)
          {
            version_rejected =
              std::string(error.what()).find("unsupported restart checkpoint schema") !=
              std::string::npos;
          }
        if (!version_rejected)
          throw std::runtime_error("unsupported checkpoint version was accepted");
        std::filesystem::remove(bad_version_path);
        std::filesystem::remove(path);
        status = EXIT_SUCCESS;
      }
    catch (const std::exception &error)
      {
        std::cerr << "restart checkpoint test failed: " << error.what() << '\n';
      }
  }
  Kokkos::finalize();
  return status;
}
