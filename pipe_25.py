from function import generate_pipe


if __name__ == "__main__":
    generate_pipe(
        theta=25,
        height1=35,
        height2=70,
        num_layers=20,
        segments1=3,
        segments2=3,
        delta_min=5.0,
        delta_max=7.5,
        output_dir="outputs",
    )
