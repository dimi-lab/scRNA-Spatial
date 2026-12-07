# Klein Bottle — Surface Walking Explorer

An interactive, self-contained browser experience for freely wandering along a Klein bottle surface, with a persistent 3D overview connecting the local walking view to the whole manifold.

## Current version

**V6:** `klein_bottle_walk_v6.html`

This version includes a curvature-aware first-person camera, yellow surface-following direction marks and arrowheads, a persistent side 3D guide, and a Hide controls / Show controls toggle.

## Run

Download the HTML file and open it in a modern browser with WebGL enabled. No installation, server, build step, external library, or internet connection is required to run it. The geometry, renderer, styles, and interaction code are embedded in the HTML. The optional reference link opens an external page.

## Controls

| Input | Action |
| --- | --- |
| W / S or up / down arrows | Move forward / backward along the surface |
| A / D | Move sideways along the surface |
| Left / right arrows | Turn heading within the local tangent plane |
| Mouse movement after clicking the walking scene, or drag | Turn heading in walking mode |
| Shift | Move faster |
| 1 | First-person surface-following view |
| 2 | Follow-the-walker view |
| 3 | Orbit overview |
| Drag in overview | Orbit the model |
| Scroll in overview | Zoom |
| H | Hide / show controls; retain the side 3D guide |
| Esc | Release pointer lock |

The interface also provides Auto-wander, Reset, speed adjustment, a trail toggle, and arrow-with-halo / orb / hidden walker-marker options. The side guide retains its own arrow marker and trail for orientation.

## What the experience demonstrates

The Klein bottle is a **two-dimensional manifold**, represented here by a self-intersecting surface in three-dimensional space. Two coordinates specify a location on the surface. The walker can move in two local directions along the curved sheet; it cannot fly freely through the surrounding volume.

The apparent crossings in the 3D representation are **not junctions**. Two distinct surface locations can occupy the same 3D position. Walking continues on the current mathematical sheet rather than switching to another sheet at a crossing.

The model uses the **figure-eight immersion**, not the familiar narrow-necked glass-bottle silhouette. The Klein bottle has no boundary and is nonorientable: there is no globally consistent choice of normal direction. A continuously transported local normal can reverse relative to its initial orientation after an appropriate loop.

## Reading the display

- **Main view:** first-person, follow, or orbit camera.
- **Yellow direction guide:** a short preview of your current heading along the surface, including forward-pointing arrowheads. It is not a prescribed route or a record of future movement.
- **Gold trail:** recent walking history.
- **Side 3D guide:** the whole immersion, walker marker, local outlined patch, trail, and heading preview in first-person mode. It remains visible when other controls are hidden.
- **Coordinate chart:** a rectangular chart with periodic and reflected edge identifications. Chart jumps represent coordinate identifications rather than physical jumps.
- **Twisted-seam counter:** counts crossings of the chosen parameter seam; it is not a count of global sides or completed topological loops.

## Geometry

For surface coordinates `u` and `v`, define:

```text
a(u,v) = cos(u/2) sin(v) - sin(u/2) sin(2v)
b(u,v) = sin(u/2) sin(v) + cos(u/2) sin(2v)

P(u,v) = ((3 + a) cos(u), b, (3 + a) sin(u))
```

The coordinate identifications are:

```text
P(u, v + 2π) = P(u, v)
P(u + 2π, -v) = P(u, v)
```

The implementation allows unwrapped coordinates for continuous movement and applies the appropriate reflection when displaying the rectangular chart.

## Surface-constrained movement

Finite differences estimate the tangent vectors `P_u` and `P_v`. The local metric is:

```text
G = [[P_u · P_u, P_u · P_v],
     [P_u · P_v, P_v · P_v]]
```

A desired displacement in the local tangent plane is converted into coordinate increments by solving the corresponding 2 × 2 metric system. The walker is then evaluated at its updated surface coordinates:

```text
walker_position = P(u, v)
```

Heading is numerically transported between successive tangent planes and reprojected onto the new tangent plane. This is an interactive numerical approximation, not an exact geodesic solver. Surface linkage depends on coordinates, not nearest-point searches in 3D.

## First-person camera

A straight tangent ray can point into empty space when a surface curves away. Earlier versions used tangent-only viewing and could therefore feel detached despite surface-constrained movement.

V6 uses the curvature-aware camera introduced in V5:

1. Integrate a short forward preview in surface coordinates using the current heading.
2. Place the eye a small distance along the current local normal for rendering clearance.
3. Aim toward a nearby point on that forward surface preview, with a small normal offset.
4. Use the current local normal as the camera up-vector.

The current parameters are:

```text
Preview length:        1.1 model units
Preview subdivisions:  55
Camera target sample:  18
Eye clearance:         0.13 model units
Target clearance:      0.012 model units
```

Vertical mouse tilt is disabled in first-person mode. Horizontal mouse input steers the heading. The camera is therefore slightly downward and curvature-aware, rather than constrained to an exactly tangent viewing direction.

**Important distinction:** the walker is constrained to the manifold; the rendering camera has an intentional normal offset. A perspective camera still uses straight viewing rays. It does not bend light along the manifold or provide an intrinsic rendering of the entire surface.

## Direction symbols

The first-person direction line, cross-marks, and arrowheads are yellow. Their geometry is evaluated from surface coordinates with small normal offsets to reduce z-fighting. The arrowhead tips use preview samples 20, 38, and 54, with curved arms sampled back toward their bases.

The side-guide walker uses an arrow and halo. Optional main-view markers include an orb or no marker. These are orientation aids, not exact representations of a physical body.

## Minimal view

Use **Hide controls** or **H** to remove the header, movement settings, statistics, coordinate chart, and crosshair. The side 3D guide and a labeled **Show controls** button remain visible. Movement and Auto-wander continue.

## Version history

| Version | Change |
| --- | --- |
| V1 | Standalone WebGL explorer with walking, follow/orbit modes, auto-wander, trail, and coordinate chart |
| V2 | Replaced the stick marker with arrow/halo and orb options; added minimal view |
| V3 | Labeled Hide/Show controls toggle; retained the 3D guide in minimal view; explained surface-only movement |
| V4 | Locked first-person viewing to the local tangent and removed vertical tilt |
| V5 | Replaced tangent-only aiming with a surface-integrated look-ahead target and added heading-preview marks |
| V6 | Changed direction marks to yellow and added surface-following arrowheads |

## Validation and limitations

JavaScript syntax was checked for V6. A prior numerical check of the V5 surface-preview and camera construction sampled 1,440 positions and headings; it checked finite preview values, attachment to the parameterized surface, tangent-heading consistency, and nondegenerate camera frames. It was not a full browser-rendering or user-experience validation of V6.

Known limitations:

- Other sheets may obscure the walker or camera view at self-intersections of the 3D immersion.
- Camera clearance and finite look-ahead do not guarantee an unobstructed view on every trajectory.
- The main scene is rendered in extrinsic 3D; it is not an intrinsic manifold visualization.
- Movement, normal transport, and direction symbols use numerical approximations.
- The displayed walking distance accumulates short 3D chords, approximating surface travel distance.
- The trail retains only recent samples, not an unlimited trajectory history.
- Pointer-lock availability depends on browser permissions and environment; dragging provides an alternative.

## Reference

Klein bottle, including the figure-eight immersion:

https://en.wikipedia.org/wiki/Klein_bottle

## Preservation note

Keep this README beside `klein_bottle_walk_v6.html`. The HTML is the executable source of truth; this document records its purpose, interaction model, implementation choices, and limitations. Future revisions should preserve free surface steering, the persistent side 3D guide, minimal-view controls, curvature-aware first-person viewing, and the yellow direction arrowheads unless explicitly changed.
