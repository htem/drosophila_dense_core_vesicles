#!/usr/bin/env python3
"""Render the DNp32 DCV video.

    cd tweetorial_video/render
    pip3 install pyvista imageio-ffmpeg opencv-python scikit-image pandas pyarrow pillow
    python3 render.py --preview            # 1080p at 3 fps: quick check -> ../DNp32_DCV_preview.mp4
    python3 render.py                      # full 4K render -> ../DNp32_DCV_4K.mp4 (+ a 1080p copy)

The video is cut into 2-second segments; each worker renders its segment straight into an mp4, so no
image files pile up. Segments live in ~/dnp32_banc_render_tmp; a re-run skips finished ones,
so it is safe to stop (Ctrl-C) and resume.
"""
import argparse, os, subprocess, sys, time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault('DNP32_ROOT', os.path.dirname(HERE))
ROOT = os.environ['DNP32_ROOT']


def ffmpeg():
    import imageio_ffmpeg
    return imageio_ffmpeg.get_ffmpeg_exe()


def render_segment(args):
    k, f0, f1, fps, W, H, tmp, crf = args
    out = os.path.join(tmp, f'seg_{k:03d}.mp4')
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        return k, 'skip', 0.0
    import scenes
    t0 = time.time(); part = out + '.part.mp4'
    cmd = [ffmpeg(), '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(fps),
           '-i', '-', '-c:v', 'libx264', '-preset', 'medium', '-crf', str(crf), '-pix_fmt', 'yuv420p', part]
    pr = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    for f in range(f0, f1):
        img = scenes.frame(f / fps, W, H).convert('RGB')
        if img.size != (W, H):
            img = img.resize((W, H))
        pr.stdin.write(img.tobytes())
    pr.stdin.close(); pr.wait()
    os.replace(part, out)
    return k, 'done', time.time() - t0


def safe_segment(args):
    try:
        return render_segment(args)
    except Exception as e:
        return args[0], 'fail', f'{type(e).__name__}: {e}'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', default='4k', choices=['4k', '1080'])
    ap.add_argument('--fps', type=int, default=30)
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 4) // 2))
    ap.add_argument('--preview', action='store_true', help='1080p, 3 fps (every 10th frame), fast check')
    ap.add_argument('--still', type=float, nargs='*', help='render single frames at these times (s) to PNG and exit')
    a = ap.parse_args()
    import scenes
    W, H = (3840, 2160) if a.res == '4k' else (1920, 1080)
    if a.still:
        for t in a.still:
            p = os.path.join(ROOT, f'still_{t:05.1f}s.png'); scenes.frame(t, W, H).save(p); print('wrote', p)
        return
    fps = a.fps
    if a.preview:
        W, H, fps = 1920, 1080, 3
    tag = f'{W}x{H}_{fps}fps'
    tmp = os.path.join(os.path.expanduser('~'), 'dnp32_banc_render_tmp', tag); os.makedirs(tmp, exist_ok=True)
    n = int(round(scenes.DURATION * fps)); seg = 2 * fps
    jobs = [(k, f0, min(f0 + seg, n), fps, W, H, tmp, 16) for k, f0 in enumerate(range(0, n, seg))]
    print(f'{n} frames at {W}x{H}, {len(jobs)} segments, {a.workers} workers -> {tmp}', flush=True)
    t0 = time.time(); done = 0
    todo = list(jobs)
    for rnd in range(5):                     # failed segments are retried in fresh processes
        failed = []
        with Pool(a.workers, maxtasksperchild=1) as pool:
            for k, st, dt in pool.imap_unordered(safe_segment, todo):
                el = time.time() - t0
                if st == 'fail':
                    failed.append(jobs[k]); print(f'  segment {k:3d} FAILED, will retry: {dt}', flush=True); continue
                done += 1
                print(f'  segment {k:3d} {st} ({dt:5.0f}s)   {done}/{len(jobs)}   elapsed {el / 60:5.1f} min', flush=True)
        if not failed:
            break
        todo = failed
    if failed:
        sys.exit(f'{len(failed)} segments still failing; re-run the same command to retry them')
    lst = os.path.join(tmp, 'list.txt')
    with open(lst, 'w') as fh:
        for k in range(len(jobs)):
            fh.write(f"file '{os.path.join(tmp, f'seg_{k:03d}.mp4')}'\n")
    name = 'DNp32_DCV_preview.mp4' if a.preview else f'DNp32_DCV_{"4K" if W == 3840 else "1080p"}.mp4'
    final = os.path.join(ROOT, name)
    subprocess.run([ffmpeg(), '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0', '-i', lst, '-c', 'copy',
                    '-movflags', '+faststart', final], check=True)
    print('wrote', final, flush=True)
    if W == 3840 and not a.preview:
        small = os.path.join(ROOT, 'DNp32_DCV_1080p.mp4')
        subprocess.run([ffmpeg(), '-y', '-loglevel', 'error', '-i', final, '-vf', 'scale=1920:1080:flags=lanczos',
                        '-c:v', 'libx264', '-preset', 'medium', '-crf', '18', '-pix_fmt', 'yuv420p', '-movflags', '+faststart',
                        small], check=True)
        print('wrote', small, flush=True)
    print(f'total {(time.time() - t0) / 60:.1f} min')


if __name__ == '__main__':
    main()
