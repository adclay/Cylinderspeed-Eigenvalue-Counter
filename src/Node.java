public class Node {
    public int value;
    public Node previous;

    public Node(int value) {
        this.value = value;
        this.previous = null;
    }

    public Node(int value, Node previous) {
        this.value = value;
        this.previous = previous;
    }
}
