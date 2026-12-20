# NightWise

NightWise is a C++ project I made to explore how route planning can take safety into account, especially when travelling at night.

The project uses a sample road network of Coimbatore and compares the fastest route with a route that considers factors like main roads, nearby shops, and hospitals.

## Features

- Find routes between locations in Coimbatore.
- Compare the fastest route and the estimated safer route.
- View travel time, distance, and safety scores.
- See both routes on an interactive map.
- Get step-by-step directions.
- Save previous route searches in a CSV file.

## Technologies Used

- C++
- Dijkstra’s Algorithm
- Graphs and Weighted Graphs
- Min Heap
- Leaflet and map tiles

## How to Run

Make sure you have a C++ compiler installed.

Compile the program

```bash
g++ -std=c++17 nightwise.cpp -o nightwise
```

Run it on Windows

```powershell
.\nightwise.exe
```

Choose your starting location and destination from the list. The program will display the routes and open the map in your browser.

An internet connection is needed to load the map.

## What I Learned

Through this project, I learned how to use graphs, priority queues, and Dijkstra’s algorithm in a practical example. I also learned how to generate an HTML map using C++.

## Future Improvements

- Add more locations and roads.
- Improve the safety scoring system.
- Include live traffic information.
- Build a graphical interface.

## Note

NightWise currently uses sample data. Its safety scores are estimates for demonstration purposes and do not guarantee real-world safety.
