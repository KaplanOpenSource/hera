import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { cleanup, fireEvent, screen } from '@testing-library/react';
import { AppletItemKind, AppletTextSize } from '../src/components/applet/layout/AppletLayout';
import { box, closeProject, lastLayout, openProject, renderEditor } from './helpers/appletLayoutEditor';

const HEADING_ID = 'heading:Parameters';

beforeEach(() => {
  openProject();
});

afterEach(() => {
  cleanup();
  closeProject();
});

describe('AppletLayoutEditor texts', () => {
  it('shows a text as plain text, not as an input, until it is clicked', () => {
    const onWrite = renderEditor();

    expect(box(HEADING_ID).getByRole('heading', { name: 'Parameters' })).toBeTruthy();
    expect(box(HEADING_ID).queryByRole('textbox')).toBeNull();

    fireEvent.mouseDown(box(HEADING_ID).getByText('Parameters'));
    fireEvent.click(box(HEADING_ID).getByText('Parameters'));

    const input = box(HEADING_ID).getByRole('textbox', { name: 'Text' });
    expect(document.activeElement).toBe(input);
    expect(onWrite).not.toHaveBeenCalled();
  });

  it('writes the typed words, and goes back to plain text on blur', () => {
    const onWrite = renderEditor();
    fireEvent.click(box(HEADING_ID).getByText('Parameters'));

    fireEvent.change(box(HEADING_ID).getByRole('textbox', { name: 'Text' }), { target: { value: 'Inputs\nhere' } });
    expect(lastLayout(onWrite).items[1]).toMatchObject({ text: 'Inputs\nhere', size: AppletTextSize.Heading });

    fireEvent.blur(box(HEADING_ID).getByRole('textbox', { name: 'Text' }));
    expect(box(HEADING_ID).queryByRole('textbox')).toBeNull();
    expect(box(HEADING_ID).getByRole('heading').textContent).toBe('Inputs\nhere');
  });

  it('does not start typing after a press that moved', () => {
    renderEditor();
    const words = box(HEADING_ID).getByText('Parameters');

    fireEvent.mouseDown(words, { clientX: 10, clientY: 10 });
    fireEvent.click(words, { clientX: 60, clientY: 10 });

    expect(box(HEADING_ID).queryByRole('textbox')).toBeNull();
  });

  it('sets the size with the size choice', () => {
    const onWrite = renderEditor();

    fireEvent.click(box(HEADING_ID).getByRole('button', { name: 'Small' }));

    expect(lastLayout(onWrite).items[1]).toMatchObject({ text: 'Parameters', size: AppletTextSize.Small });
    expect(box(HEADING_ID).queryByRole('heading')).toBeNull();
    expect(box(HEADING_ID).getByText('Parameters')).toBeTruthy();
  });

  it('shows a grey placeholder for an empty text', () => {
    renderEditor({
      items: [{ id: 't1', kind: AppletItemKind.Text, text: '', size: AppletTextSize.Normal, x: 0, y: 0, w: 12, h: 1 }],
    });

    expect(box('t1').getByText('Text')).toBeTruthy();
    expect(box('t1').queryByRole('textbox')).toBeNull();
  });
});
