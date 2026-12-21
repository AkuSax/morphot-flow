"""Fixed independent dominant-blob diagnostic. Never changes the transform."""
import numpy as np
from scipy import ndimage as nd
from PIL import Image


def peak(rgb, scale, histology):
    # Work at about 0.25 microns per pixel. Preserve the physical field.
    n = max(8, round(rgb.shape[0]*scale/.25))
    a = np.asarray(Image.fromarray(rgb).resize((n, n), Image.Resampling.BOX), float)
    step = scale*rgb.shape[0]/n
    if histology:
        od = -np.log((a+1)/256)
        field = np.maximum(0, 1.88*od[:,:,0]-.07*od[:,:,1]-1.14*od[:,:,2])
    else:
        field = 1-a.mean(axis=2)/255
    if np.ptp(field) < .03:
        return np.zeros(2), 0.
    sigma = 1.65/step
    response = (-sigma**2*nd.gaussian_laplace(field, sigma) if histology
                else nd.gaussian_filter(field, sigma))
    y, x = np.unravel_index(response.argmax(), response.shape)
    val = response[y,x]
    yy, xx = np.ogrid[:n,:n]
    other = response[(yy-y)**2+(xx-x)**2 > (4/step)**2]
    quality = 0.
    if val > .02 and other.size and min(y,x,n-1-x,n-1-y)*step >= 1:
        quality = float(np.clip(1-other.max()/val,0,1))
    return np.array([x,y])*step, quality


def estimate(left, right, um_per_pixel):
    if left.shape != right.shape or left.shape[0] != left.shape[1] or not 0 < um_per_pixel < 10:
        raise ValueError("Check scale and panel geometry")
    h, q = peak(left, um_per_pixel, True)
    s, r = peak(right, um_per_pixel, False)
    return (*map(float,s-h), min(q,r))


def panels(path):
    from phase2.production.registration.gui import detect_panel_boxes
    with Image.open(path) as im:
        im = im.convert("RGB")
        g = detect_panel_boxes(im)
        def crop(p):
            return np.asarray(im.crop((round(p.x0)+2,round(p.y0)+2,
                                       round(p.x1)-2,round(p.y1)-2)).resize((300,300)))
        return crop(g.he_panel), crop(g.tx_panel), (1-4/g.he_panel.height)*.1
