"""Creates and displays a dynamic network visualization of gene activities in a subgraph.

    Args:
        animation_frames (list): A list of dictionaries, where each dictionary
                                 represents a frame and contains 'graph', 'activities',
                                 and 'time_point'.
        pos (dict): A dictionary of fixed node positions for consistent layout.
        min_activity (float): The global minimum gene activity for color normalization.
        max_activity (float): The global maximum gene activity for color normalization.
        gif_output_path (Path, optional): Path to save the animation as a GIF. Defaults to None.
        html_output (bool, optional): Whether to attempt displaying as HTML in notebook.
                                      Defaults to True.
"""    

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import networkx as nx
import numpy as np
import matplotlib.animation as animation
from IPython.display import HTML, display, Image # Import Image for GIF display
from pathlib import Path
import inspect

def create_dynamic_subgraph_animation(
    animation_frames: list,
    pos: dict,
    min_activity: float,
    max_activity: float,
    gif_output_path: Path = None,
    html_output: bool = True
):
       

        """Creates and displays a dynamic network visualization of gene activities in a subgraph.
    
        Args:
            animation_frames (list): A list of dictionaries, where each dictionary
                                     represents a frame and contains 'graph', 'activities',
                                     and 'time_point'.
            pos (dict): A dictionary of fixed node positions for consistent layout.
            min_activity (float): The global minimum gene activity for color normalization.
            max_activity (float): The global maximum gene activity for color normalization.
            gif_output_path (Path, optional): Path to save the animation as a GIF. Defaults to None.
            html_output (bool, optional): Whether to attempt displaying as HTML in notebook.
                                          Defaults to True.
        """
    
        if not animation_frames:
            print("No animation frames provided. Cannot create animation.")
            return
    
        fig, ax = plt.subplots(figsize=(12, 10))
        ax.axis('off')
        cmap = plt.cm.viridis
    
        # Initial plot elements (draw the first frame)
        initial_frame = animation_frames[0]
        initial_graph = initial_frame['graph']
        initial_activities = initial_frame['activities']
        initial_time_point = initial_frame['time_point']
    
        initial_node_colors_normalized = []
        for node in initial_graph.nodes():
            activity = initial_activities.get(node, 0.0)
            if (max_activity - min_activity) > 0:
                normalized_activity = (activity - min_activity) / (max_activity - min_activity)
            else:
                normalized_activity = 0.0
            initial_node_colors_normalized.append(normalized_activity)
    
        nodes = nx.draw_networkx_nodes(initial_graph, pos, node_color=initial_node_colors_normalized, cmap=cmap, ax=ax, node_size=50)
        edges = nx.draw_networkx_edges(initial_graph, pos, ax=ax, alpha=0.3, width=0.5)
    
        cbar = plt.colorbar(nodes, ax=ax, orientation='vertical', fraction=0.046, pad=0.04, label='Gene Activity')
        ax.set_title(f"Dynamic Module Edges - Time Point {initial_time_point}")
    
        # Define the animation update function
        def update(frame_index):
            current_frame = animation_frames[frame_index]
            current_graph = current_frame['graph']
            current_activities = current_frame['activities']
            current_time_point = current_frame['time_point']
    
            node_colors_normalized = []
            for node in current_graph.nodes():
                activity = current_activities.get(node, 0.0)
                if (max_activity - min_activity) > 0:
                    normalized_activity = (activity - min_activity) / (max_activity - min_activity)
                else:
                    normalized_activity = 0.0
                node_colors_normalized.append(normalized_activity)
    
            ax.clear()
            ax.axis('off')
    
            nodes_new = nx.draw_networkx_nodes(current_graph, pos, node_color=node_colors_normalized, cmap=cmap, ax=ax, node_size=50)
            edges_new = nx.draw_networkx_edges(current_graph, pos, ax=ax, alpha=0.3, width=0.5)
    
            ax.set_title(f"Dynamic Module Edges - Time Point {current_time_point}")
    
            return nodes_new, edges_new, ax.title
    
        # Create the animation
        ani = animation.FuncAnimation(fig, update, frames=len(animation_frames),
                                      blit=False, interval=200, repeat=False)
    
        plt.close(fig)
    
        if gif_output_path:
            try:
                print(f"Attempting to save animation as GIF to {gif_output_path}...")
                ani.save(gif_output_path, writer='pillow', fps=5, dpi=100)
                display(Image(filename=gif_output_path))
                print(f"Animation saved as {gif_output_path} and displayed.")
            except Exception as e:
                print(f"Could not save or display animation as GIF: {e}")
                print("Ensure 'imagemagick' (for GIF) or 'ffmpeg' (for MP4) are installed if saving locally, or reduce frame count/size.")
    
        if html_output:
            try:
                print("Attempting to render animation as HTML...")
                html_output_ani = HTML(ani.to_jshtml())
                display(html_output_ani)
                print("Animation rendered successfully as HTML.")
            except Exception as e:
                print(f"Could not render animation directly as HTML: {e}")
                print("HTML rendering failed.")
