// Cuts streamed text into whole lines and reads each as JSON; a line cut across reads waits for its end.
export class JsonLinesSplitter {
  private rest = '';

  push(text: string): any[] {
    const lines = (this.rest + text).split('\n');
    this.rest = lines.pop() ?? '';
    const messages: any[] = [];
    for (const line of lines) {
      if (line.trim()) {
        messages.push(JSON.parse(line));
      }
    }
    return messages;
  }

  // The last line, when the stream ended without a line break.
  end(): any[] {
    return this.push('\n');
  }
}
