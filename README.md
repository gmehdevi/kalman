# Kalman Filter Trajectory Estimation

A C++ trajectory estimator that combines an IMU sensor stream with intermittent GPS measurements. The filter uses a custom linear algebra library: matrix initialisation and overloaded arithmetic keep the implementation close to the state and measurement equations.

The current model estimates position, velocity and acceleration in three dimensions. GPS measurements are weighted according to their residuals and uncertainty, limiting the influence of unreliable readings.

![Illustrative Kalman prediction and measurement update loop](docs/images/overview.svg)

*Illustrative placeholder showing the estimator loop.*

## How it works

- A nine-component state tracks position, velocity and acceleration.
- Prediction uses a constant-acceleration model with a fixed `0.01` second timestep.
- Acceleration is updated from IMU messages; GPS updates are applied when present.
- Direction aligns the motion model and is not an independently estimated state.
- The measurement update uses the Joseph covariance form. GPS covariance is scaled using residual magnitude and normalised innovation statistics.

[`kalman.hpp`](kalman.hpp) contains the model, prediction and update steps. [`CHANGES.md`](CHANGES.md) explains how the current formulation differs from earlier versions.

## Build

The project uses GNU C++17, Make and Boost.Asio. The repository includes Boost headers under `include/boost` and the custom matrix/vector headers under `include/`.

```sh
git clone https://github.com/gmehdevi/kalman.git
cd kalman
make
```

`make speed` builds with optimisation. `make bonus` also enables additional diagnostic output.

## Run with the supplied stream

The repository includes the Linux sensor-stream executable used by the test scripts. Start it in one terminal:

```sh
./imu-sensor-stream-linux --duration 10
```

Then start the filter from the same directory in another terminal:

```sh
./kalman --acc 1e-6 --gyr 1e-4 --gps 1e-2 -t 5
```

The filter sends a `READY` handshake to `127.0.0.1:4242`, receives sensor messages and returns estimated positions over UDP. It writes received messages to `log.txt`.

## Parameters and inspection

| Option | Role |
| --- | --- |
| `--process_noise` | Scale the model's process noise |
| `--acc` | Set the acceleration noise parameter |
| `--gyr` | Set the direction noise parameter used during initialisation |
| `--gps` | Set the base GPS noise parameter |
| `-n` | Scale the sensor-noise assumptions |
| `-t` | Adjust the GPS tolerance parameter |
| `-p` | Print positions and write covariance diagnostics to `variances.txt` |

[`tester.sh`](tester.sh) runs repeated simulations; [`bonus.sh`](bonus.sh) contains additional noise and timing scenarios. Optional trajectory visualisation is available through `graph_vtk/` and `make graph`, which require CMake and VTK.

The parser, units and fixed timestep are specific to the supplied stream. Using another sensor source requires matching those assumptions. The bundled stream executable is not accompanied by its source in this repository.
