public class LinkedList {
    public Node end;
    public int length = 0;

    public LinkedList(int value) {
        this.end = new Node(value);
    }

    public void append(int value) {
        this.end = new Node(value, this.end);
        length++;
    }
}
