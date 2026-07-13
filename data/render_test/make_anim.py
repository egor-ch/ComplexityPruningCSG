import cv2
import numpy as np
import glob
import os
from PIL import Image

def create_video_from_ppm(ppm_dir, output_video, fps=30, codec='mp4v'):
    """
    Create a video from a series of PPM images.
    
    Parameters:
    ppm_dir (str): Directory containing PPM images
    output_video (str): Output video filename (should end with .mp4)
    fps (int): Frames per second
    codec (str): FourCC codec code
    """
    # Get a list of all PPM files in the directory
    ppm_files = sorted(glob.glob(os.path.join(ppm_dir, "*.ppm")))
    
    if not ppm_files:
        print(f"No PPM files found in {ppm_dir}")
        return
    
    print(f"Found {len(ppm_files)} PPM files.")
    
    # Get the dimensions from the first image
    sample = Image.open(ppm_files[0])
    width, height = sample.size
    
    # Define the codec and create VideoWriter object
    fourcc = cv2.VideoWriter_fourcc(*codec)
    out = cv2.VideoWriter(output_video, fourcc, fps, (width, height))
    
    for ppm_file in ppm_files:
        try:
            # Read with PIL to ensure proper PPM handling
            pil_img = Image.open(ppm_file)
            # Convert PIL image to numpy array for OpenCV
            img = np.array(pil_img.convert('RGB'))
            # OpenCV uses BGR, not RGB
            img = cv2.cvtColor(img, cv2.COLOR_RGB2BGR)
            
            # Write the frame
            out.write(img)
            
        except Exception as e:
            print(f"Error processing {ppm_file}: {e}")
    
    # Release everything when done
    out.release()
    print(f"Video created successfully: {output_video}")
    print(f"FPS: {fps}")

# Example usage
if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Create a video from PPM images.")
    parser.add_argument("--input_dir", required=True, help="Directory containing PPM images")
    parser.add_argument("--output", required=True, help="Output video filename (e.g., output.mp4)")
    parser.add_argument("--fps", type=int, default=30, help="Frames per second")
    
    args = parser.parse_args()
    
    create_video_from_ppm(args.input_dir, args.output, args.fps)