# Render the inflated model mesh with the four views and parcel edges used in script 07.
# The companion R script supplies model-ordered vertices, faces, atlas labels and activation masks.
# Outputs are 1800 x 1420 PNGs under plots/surface/area_<limit>/<contrast>/.
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

inputs, output = map(Path, sys.argv[1:])
contrasts = ["CTR > DEP", "DEP > CTR", "CTR average", "DEP average", "CTR and DEP average"]
folders = ["CTR_gt_DEP", "DEP_gt_CTR", "CTR_average", "DEP_average", "CTR_DEP_average"]
limits = (20, 30, 40)
pages = {(limit, name): Image.new("RGB", (1800, 1420), "white") for limit in limits for name in contrasts}

# Use paired system fonts on macOS and Linux.
for font_dir, regular, bold in [
    ("/System/Library/Fonts/Supplemental", "Arial.ttf", "Arial Bold.ttf"),
    ("/usr/share/fonts/truetype/liberation2", "LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf"),
    ("/usr/share/fonts/truetype/dejavu", "DejaVuSans.ttf", "DejaVuSans-Bold.ttf"),
]:
    if (Path(font_dir) / regular).is_file() and (Path(font_dir) / bold).is_file():
        label_font = ImageFont.truetype(str(Path(font_dir) / regular), 24)
        title_font = ImageFont.truetype(str(Path(font_dir) / bold), 32)
        break
else:
    raise RuntimeError("Install Arial, Liberation Sans or DejaVu Sans for figure labels.")

def polydata(points, cells, lines=False):
    vertices = vtk.vtkPoints()
    vertices.SetData(numpy_to_vtk(np.ascontiguousarray(points), deep=True))
    indices = vtk.vtkCellArray()
    indices.SetData(cells.shape[1], numpy_to_vtkIdTypeArray(np.ascontiguousarray(cells, dtype=np.int64).ravel(), deep=True))
    mesh = vtk.vtkPolyData()
    mesh.SetPoints(vertices)
    if lines:
        mesh.SetLines(indices)
    else:
        mesh.SetPolys(indices)
    return mesh

scene = vtk.vtkRenderer()
scene.SetBackground(1, 1, 1)
window = vtk.vtkRenderWindow()
window.SetOffScreenRendering(True)
window.SetShowWindow(False)
window.SetMultiSamples(4)
window.SetSize(1000, 800)
window.AddRenderer(scene)

for hemisphere, side in [("Left", "L"), ("Right", "R")]:
    data = np.loadtxt(inputs / f"cortex{side}_vertices.txt")
    vertices, labels, gray = data[:, :3], data[:, 3], data[:, 4].astype(bool)
    faces = np.loadtxt(inputs / f"cortex{side}_faces.txt", dtype=int)
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(polydata(vertices, faces))
    normals.SplittingOff()
    normals.AutoOrientNormalsOn()
    normals.Update()
    mesh = normals.GetOutput()
    assert mesh.GetNumberOfPoints() == len(vertices) and np.array_equal(vtk_to_numpy(mesh.GetPoints().GetData()), vertices)
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(mesh)
    mapper.SetColorModeToDirectScalars()
    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetInterpolationToPhong()
    actor.GetProperty().SetAmbient(0.24)
    actor.GetProperty().SetDiffuse(0.76)
    actor.GetProperty().SetSpecular(0)
    scene.AddActor(actor)

    # Each atlas border runs from the midpoint of a differently labeled edge to the face center.
    centers = vertices[faces].mean(axis=1)
    segments = []
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        crosses_border = labels[faces[:, i]] != labels[faces[:, j]]
        crossing = faces[crosses_border]
        mid = (vertices[crossing[:, i]] + vertices[crossing[:, j]]) / 2
        segments.append(np.stack([mid, centers[crosses_border]], axis=1))
    endpoints = np.concatenate(segments).reshape(-1, 3)
    borders = vtk.vtkPolyDataMapper()
    borders.SetInputData(polydata(endpoints, np.arange(len(endpoints)).reshape(-1, 2), lines=True))
    borders.SetResolveCoincidentTopologyToPolygonOffset()
    borders.SetRelativeCoincidentTopologyLineOffsetParameters(0, -2)
    edge_actor = vtk.vtkActor()
    edge_actor.SetMapper(borders)
    edge_actor.GetProperty().SetColor(23/255, 44/255, 68/255)
    edge_actor.GetProperty().LightingOff()
    edge_actor.GetProperty().SetLineWidth(1.25)
    scene.AddActor(edge_actor)

    center = (vertices.max(axis=0) + vertices.min(axis=0)) / 2
    for view in ["lateral", "medial"]:
        sign = -1 if (side, view) in [("L", "lateral"), ("R", "medial")] else 1
        camera = scene.GetActiveCamera()
        camera.SetFocalPoint(*center)
        camera.SetPosition(*(center + [400 * sign, 0, 0]))
        camera.SetViewUp(0, 0, 1)
        camera.ParallelProjectionOn()
        camera.SetParallelScale(76)
        scene.ResetCameraClippingRange()
        x = 459 if side == "L" else 1341
        y = 440 if view == "lateral" else 1093
        for limit in limits:
            active = np.loadtxt(inputs / f"cortex{side}_{limit}.txt", dtype=int) == 1
            for cc, name in enumerate(contrasts):
                colors = np.tile(np.uint8([204, 212, 217]), (len(vertices), 1))
                colors[gray] = [136, 136, 136]
                colors[active[:, cc]] = [255, 101, 0]
                mesh.GetPointData().SetScalars(numpy_to_vtk(colors, deep=True))
                window.Render()
                capture = vtk.vtkWindowToImageFilter()
                capture.SetInput(window)
                capture.ReadFrontBufferOff()
                capture.Update()
                rgb = vtk_to_numpy(capture.GetOutput().GetPointData().GetScalars()).reshape(800, 1000, 3)[::-1]
                ry, rx = np.where(rgb.min(axis=2) < 250)
                assert min(rx) > 0 and max(rx) < 999 and min(ry) > 0 and max(ry) < 799
                pic = Image.fromarray(rgb[min(ry):max(ry)+1, min(rx):max(rx)+1])
                pic.thumbnail((810, 540), Image.Resampling.LANCZOS)
                page = pages[limit, name]
                page.paste(pic, (x - pic.width//2, y - pic.height//2))
                ImageDraw.Draw(page).text((x, y - 302), hemisphere + " " + view, fill="black", font=label_font, anchor="mm")
    scene.RemoveAllViewProps()
window.Finalize()

for limit in limits:
    for name, folder in zip(contrasts, folders):
        page = pages[limit, name]
        title = f"{name}   |   Area {limit}   |   Active cortex in orange"
        ImageDraw.Draw(page).text((900, 50), title, fill="black", font=title_font, anchor="mm")
        path = output / "plots" / "surface" / f"area_{limit}" / folder / "inflated_destrieux_overlay.png"
        path.parent.mkdir(parents=True, exist_ok=True)
        pending = path.with_suffix(".pending.png")
        page.save(pending)
        pending.replace(path)
        print(path.relative_to(output))
